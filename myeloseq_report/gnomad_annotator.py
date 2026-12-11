"""gnomad_annotator.py: gnomAD v2.1.1 (GRCh37/hg19) allele frequencies for Ion Reporter calls.

Resources are built once by build_gnomad_panel.sh (panel-restricted gnomAD VCFs + b37 reference
sequence for the same regions). Only the Python standard library is needed at run time.
"""
import bisect
import gzip


class GnomadAnnotator(object):

    VCF_FIELDS = ('AF', 'AF_popmax', 'popmax', 'faf95', 'nhomalt')

    def __init__(self, vcfs, ref_fasta, filter_fields=('AF', 'AF_popmax')):
        """vcfs: {source name: panel vcf.gz}; filter_fields: numeric fields whose max is the filter AF."""
        self.filter_fields = tuple(filter_fields)
        self._ref = {}
        self._load_fasta(ref_fasta)
        self.sites = {}
        for source, path in vcfs.items():
            self._load_vcf(source, path)

    def _load_fasta(self, path):
        # headers are <chrom>:<start>-<end>, 1-based inclusive, as written by samtools faidx
        name, chunks = None, []
        with open(path) as f:
            for line in f:
                line = line.strip()
                if line.startswith(">"):
                    self._add_ref(name, chunks)
                    name, chunks = line[1:], []
                elif line:
                    chunks.append(line)
        self._add_ref(name, chunks)
        for chrom in self._ref:
            self._ref[chrom].sort()

    def _add_ref(self, name, chunks):
        if name is None:
            return
        chrom, span = name.rsplit(":", 1)
        start = int(span.split("-")[0])
        self._ref.setdefault(chrom, []).append((start, "".join(chunks).upper()))

    def ref_base(self, chrom, pos):
        intervals = self._ref.get(chrom)
        if not intervals:
            return None
        i = bisect.bisect_right(intervals, (pos, "\uffff")) - 1
        if i < 0:
            return None
        start, seq = intervals[i]
        offset = pos - start
        return seq[offset] if 0 <= offset < len(seq) else None

    def normalize(self, chrom, pos, ref, alt):
        """Trim shared bases and left-align indels against the reference (vt normalize algorithm)."""
        chrom, ref, alt = self._chrom(chrom), ref.upper(), alt.upper()
        if ref == alt:
            return None
        start = (pos, ref, alt)
        while True:
            changed = False
            if ref and alt and ref[-1] == alt[-1]:
                ref, alt, changed = ref[:-1], alt[:-1], True
            if not ref or not alt:
                base = self.ref_base(chrom, pos - 1)
                if base is None:
                    # outside the cached sequence: trim only, without left-shifting
                    pos, ref, alt = start
                    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
                        ref, alt = ref[:-1], alt[:-1]
                    break
                ref, alt, pos, changed = base + ref, base + alt, pos - 1, True
            if not changed:
                break
        while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
            ref, alt, pos = ref[1:], alt[1:], pos + 1
        return chrom, pos, ref, alt

    @staticmethod
    def _chrom(chrom):
        chrom = str(chrom)
        return chrom[3:] if chrom.startswith("chr") else chrom

    def _load_vcf(self, source, path):
        with gzip.open(path, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                cols = line.rstrip("\n").split("\t", 8)
                chrom, pos, ref, alts, info = cols[0], int(cols[1]), cols[3], cols[4].split(","), cols[7]
                values = {}
                for item in info.split(";"):
                    key, _, value = item.partition("=")
                    if key in self.VCF_FIELDS:
                        values[key] = value.split(",")
                for i, alt in enumerate(alts):
                    key = self.normalize(chrom, pos, ref, alt)
                    if key is None:
                        continue
                    record = {}
                    for field, vals in values.items():
                        value = vals[i] if i < len(vals) else vals[-1]
                        if value in ("", "."):
                            continue
                        record[field] = value if field == 'popmax' else float(value)
                    self.sites.setdefault(key, {})[source] = record

    def lookup(self, chrom, pos, ref, alt):
        key = self.normalize(chrom, pos, ref, alt)
        return self.sites.get(key, {}) if key else {}

    def annotate(self, locus, ref, genotype):
        """Summarise gnomAD for one Ion Reporter TSV row (locus chr:pos, ref, genotype a1/a2).

        With several alt alleles the largest frequency is reported.
        """
        out = {'gnomAD_AF': None, 'gnomAD_AF_popmax': None, 'gnomAD_popmax': None,
               'gnomAD_filter_AF': None, 'gnomAD_match': None}
        try:
            chrom, pos = str(locus).split(":")[:2]
            pos = int(pos.split("-")[0])
            ref = str(ref)
            alts = []
            for allele in str(genotype).split("/"):
                if allele not in (ref, ".", "", "nan") and allele not in alts:
                    alts.append(allele)
        except (ValueError, AttributeError):
            return out
        matched = set()
        for alt in alts:
            for source, record in self.lookup(chrom, pos, ref, alt).items():
                matched.add(source)
                af, popmax = record.get('AF'), record.get('AF_popmax')
                if af is not None and (out['gnomAD_AF'] is None or af > out['gnomAD_AF']):
                    out['gnomAD_AF'] = af
                if popmax is not None and (out['gnomAD_AF_popmax'] is None or popmax > out['gnomAD_AF_popmax']):
                    out['gnomAD_AF_popmax'] = popmax
                    out['gnomAD_popmax'] = "%s(%s)" % (record.get('popmax', ''), source)
                for field in self.filter_fields:
                    value = record.get(field)
                    if isinstance(value, float) and (out['gnomAD_filter_AF'] is None or value > out['gnomAD_filter_AF']):
                        out['gnomAD_filter_AF'] = value
        if matched:
            out['gnomAD_match'] = ",".join(sorted(matched))
        return out
