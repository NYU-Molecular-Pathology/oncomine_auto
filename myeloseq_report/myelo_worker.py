"""myelo_worker.py: Automated workflow for oncomine myeloid assay."""
# Version 4.0 - compatible with new IR; BAM downloading module
__author__      = "Kelsey Zhu, Summer Yang"
__copyright__   = "Copyright 2022, Langone Pathlab"

import requests
import os
import glob
import pandas as pd
import numpy as np
import re
import ast
from time import time
import logging
from pandas.api.types import is_string_dtype
from pandas.api.types import is_numeric_dtype
import configparser
import urllib3
import shutil
import sys
import zipfile
import subprocess
#from ion_automation.myeloidseq.dropout_worker import dropout
from dropout_worker import dropout

logging.basicConfig(level=logging.DEBUG, format='%(asctime)s - %(name)s - %(levelname)s - %(message)s')
logger = logging.getLogger("ion_reporter")
RESULTS = list()


def normalize_name(value):
    """Trim spaces, including a non-breaking space, from a sample-sheet name."""
    if value is None:
        return ""
    return str(value).replace("\xa0", " ").strip()


class myeloseq(object):
    GNOMAD_COLS = ['gnomAD_AF', 'gnomAD_AF_popmax', 'gnomAD_popmax']

    def __init__(self, conf_file):
        self.conf_file = conf_file
        config = configparser.ConfigParser()
        config.read(conf_file)
        self.HOST = config['DEFAULT']['HOST']
        self.TOKEN = config['DEFAULT']['TOKEN']
        self.UID = config['DEFAULT']['UID']
        self.MYELOSEQ_HOME = config['MYELOSEQ']['MYELOSEQ_HOME']
        self.VAR_HOME = config['MYELOSEQ']['VAR_HOME']
        self.WORK_DIR = config['MYELOSEQ']['WORK_DIR']
        self.DEST_PATH = config['MYELOSEQ']['DEST_PATH']
        self.AA_CODES = config['MYELOSEQ']['AA_CODES']
        self.MYELOSEQ_GENES = config['MYELOSEQ']['MYELOSEQ_GENES']
        self.INCL_FUNCS = config['MYELOSEQ']['INCL_FUNCS'].split(",")
        self.EXCL_CALLS = config['MYELOSEQ']['EXCL_CALLS'].split(",")
        self.LOCATIONS = config['MYELOSEQ']['LOCATIONS'].split(",")
        self.STYLE_CSS = config['MYELOSEQ']['STYLE_CSS']
        self.VAR_TYPES = config['SOLID']['VAR_TYPES'].split(";")
        self.BAM_DIR = config['DEFAULT']['BAM_DOWNLOADS_DIR']
        # Blank until the QC JSON/PDF/CSV directory is chosen. Files for a run
        # are written to QC_INPUTS_DIR/<run_id>. {run_id} in the path is still
        # replaced with the worksheet run id.
        self.QC_INPUTS_DIR = config['MYELOSEQ'].get('QC_INPUTS_DIR', '').strip()
        # MAF_SOURCE=gnomad uses gnomAD v2.1.1 (GRCh37), falling back to exac AF_Adj
        # for calls with no gnomAD match. MAF_SOURCE=exac uses the TSV exac AF_Adj only.
        self.MAF_SOURCE = config['MYELOSEQ'].get('MAF_SOURCE', 'gnomad').strip().lower()
        self._gnomad = None
        if self.MAF_SOURCE == 'gnomad':
            from gnomad_annotator import GnomadAnnotator
            self._gnomad = GnomadAnnotator(
                {'exomes': config['MYELOSEQ']['GNOMAD_EXOMES'], 'genomes': config['MYELOSEQ']['GNOMAD_GENOMES']},
                config['MYELOSEQ']['GNOMAD_REF'],
                filter_fields=config['MYELOSEQ'].get('GNOMAD_FILTER_FIELDS', 'AF,AF_popmax').split(","))
        elif self.MAF_SOURCE != 'exac':
            raise ValueError("MAF_SOURCE must be exac or gnomad, got %s" % self.MAF_SOURCE)

        self.codon_df = pd.read_csv(self.AA_CODES, sep=',')
        self.myeloseq_68genes = pd.read_excel(self.MYELOSEQ_GENES, engine='openpyxl', sheet_name='68-gene', skiprows=0)
        self.nyu_myeloseq_50genes = pd.read_excel(self.MYELOSEQ_GENES, engine='openpyxl', sheet_name='50-gene', skiprows=0)
        # Fusion isoforms are ENST on the Oncomine panel. The report writes the versioned
        # hg19 NM from QC_data/Oncomine_Myeloid_v1_fusion_nm.hg19.tsv (refseq column).
        # How that table is rebuilt: fusion_transcript/README.md.
        self.FUSION_TRANSCRIPTS = config['MYELOSEQ'].get(
            'FUSION_TRANSCRIPTS',
            os.path.join(os.path.dirname(self.MYELOSEQ_GENES), "Oncomine_Myeloid_v1_fusion_nm.hg19.tsv"))
        self.fusion_nm = self._load_fusion_nm(self.FUSION_TRANSCRIPTS)

        self._workbook = None
        self._dropout = dropout(conf_file)

    @property
    def workbook(self):
        return self._workbook

    @workbook.setter
    def workbook(self, value):
        self._workbook = value

    def __del__(self):
        self._workbook = None

    def get_coverage(self, row):
        try:
            m = re.search(r'.*;DP=([0-9]+);.*', row['INFO'])
            return m.group(1)
        except:
            return None

    def get_AF(self, row):
        try:
            m = re.search(r'AF=(.+);AO=.*;TYPE=(.*);VARB=(.*);HS;.*', row['INFO'])
            af_list = m.group(1).split(",")
            if len(af_list) > 1:
                idx = af_list.index(max(af_list))
                return "%s:%s:%s:%s" %(row['ALT'].split(",")[idx], max(af_list),
                                       m.group(2).split(",")[idx], m.group(3).split(",")[idx])
            else:
                return "%s:%s:%s:%s" %(row['ALT'],m.group(1),m.group(2), m.group(3))
        except:
            return None

    def get_func_row(self, row):
        try:
            m = re.search(r'AF=.*;HS;FUNC=(.*)', row['INFO'])
            func = ast.literal_eval(m.group(1))[0]
            return "%s:%s:%s" %(func['transcript'], func['gene'],func['exon'])
        except:
            return None

    def get_tumor_AF(self, row):
        return row['allele_frequency_%']

    def csv_fusion_count(self, value, variant_type):
        """Fusion read counts for the CSV. Other variant types stay blank, and whole numbers drop the decimal."""
        if variant_type != 'FUSION':
            return ""
        try:
            if pd.isna(value) or value == 'NA' or value == '':
                return ""
        except TypeError:
            return ""
        try:
            n = float(value)
            if n.is_integer():
                return str(int(n))
        except (TypeError, ValueError):
            return str(value)
        return str(value)

    def is_artifact(self, row):
        if row['type'] == 'SNV':
            ref, alt = tuple(row['genotype'].split("/"))
            if ref != alt and row['ref'] not in row['genotype']:
                return True
        return False

    def get_ExAC_info(self, row):
        try:
            val = str(row['5000Exomes'])
            # 5000Exomes is GMAF=<af>[:<af2>]:AMAF=<af>[:<af2>]:EMAF=<af>[:<af2>].
            # A second frequency is part of the same population, so it must not
            # be treated as the next field. Commas keep the later ':' split intact.
            def population(key):
                number = r'(?:\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)'
                m = re.search(r'(?:^|:)%s=(%s(?::%s)*)' % (key, number, number), val)
                return m.group(1).replace(":", ",") if m else "NA"
            return "%s:%s:%s" % (population("AMAF"), population("GMAF"), population("EMAF"))
        except:
            return "NA:NA:NA"

    def get_read_depth(self, row):
        try:
            return row['allele_coverage'].split(",")[1].split("=")[1]
        except:
            return None

    def ref_alt_depth(self, row):
        """REF/ALT counts from allele_coverage, matched by allele. Blank for fusions and rows with no split."""
        try:
            if row.get('type') == 'FUSION':
                return ""
            text = row.get('allele_coverage')
            if not isinstance(text, str) or "=" not in text:
                return ""
            counts = {}
            for part in text.split(","):
                allele, _, n = part.partition("=")
                n = n.strip()
                if re.fullmatch(r"\d+\.0+", n):
                    n = n.split(".", 1)[0]
                if allele and n != "":
                    counts[allele] = n
            ref = str(row.get('ref', ""))
            alt = next((a for a in str(row.get('genotype', "")).split("/") if a and a != ref), "")
            if ref not in counts or alt not in counts:
                return ""
            return "%s/%s" % (counts[ref], counts[alt])
        except Exception:
            return ""

    def get_alt_maf(self, row):
        # exac is AF_EAS=<af>[;<af2>]:...:AF_Adj=<af>[;<af2>]:... with one value per alt allele
        try:
            m = re.search(r'(?:^|:)AF_Adj=([^:]*)', str(row['exac']), re.IGNORECASE)
            values = [float(v) for v in m.group(1).split(";") if v.strip() not in ("", ".")]
            return max(values) if values else None
        except:
            return None

    def is_hotspot(self, row):
        try:
            return "Hotspot" in row['Oncomine Variant Annotator v3.2']
        except:
            return False

    def is_mnv(self, row):
        try:
            return "[" in row['protein'] or "," in row['protein'] or ";" in row['protein']
        except:
            return False

    def get_download_link(self, sample):
        """
        Return a tuple (download_link, name) or None if not found.
        Iterates v1, v2, ... and returns the last valid one.
        """
        sample = normalize_name(sample)
        try:
            headers = {
                "Content-Type": "application/x-www-form-urlencoded",
                "Authorization": self.TOKEN,
            }
            i = 1
            last_ok = None

            while True:
                params = {"name": f"{sample}_v{i}", "format": "json"}
                r = requests.get(
                    f"https://{self.HOST}/api/v1/getvcf",
                    headers=headers,
                    params=params,
                    verify=False,
                    timeout=180,
                )
                print(r.status_code, r.text)
                if r.status_code == 200:
                    last_ok = r
                    i += 1
                else:
                    break

            if not last_ok:
                return None

            j = last_ok.json()

            # Pull out fields depending on structure
            if isinstance(j, list) and j:
                data_links = j[0].get("data_links")
                name_field = j[0].get("name")
            elif isinstance(j, dict):
                data_links = j.get("data_links")
                name_field = j.get("name")
            else:
                data_links = None
                name_field = None

            # Normalize data_links to a single string
            if isinstance(data_links, list):
                data_links = data_links[0] if data_links else None

            if data_links:
                return str(data_links), name_field
            else:
                return None
        except Exception:
            return None


    def download_zip(self, sample):
        """
        download the zip from the returned link, unzip locally.
        """
        try:
            print("downloading zip")
            download_link= self.get_download_link(sample)[0]

            if not download_link:
                return None, None, None
            download_link = download_link.replace(
            "https://DPZNKD3:443", f"https://{self.HOST}", 1)
            print("printing:", download_link)
            # Ensure destination directories exist

            # Decide a filename for the zip
            # Try Content-Disposition; else use URL; else fall back to sample.zip
            headers = {
                "Content-Type": "application/x-www-form-urlencoded",
                "Authorization": self.TOKEN}
            
            r = requests.get(download_link, headers=headers, timeout=120, allow_redirects=False, stream=True, verify=False)
            r

            os.makedirs(self.VAR_HOME, exist_ok=True) 
            output_zip=os.path.join(self.VAR_HOME, "temp.zip")

            with open(output_zip, "wb") as f:
                for chunk in r.iter_content(chunk_size=1024 * 1024):
                    if chunk:  # keep-alive chunks can be empty
                        f.write(chunk)
                print(f"Saved: {output_zip}")
            return output_zip

        except Exception as e:
            import traceback
            print("ERROR:", type(e).__name__, str(e), flush=True)
            traceback.print_exc()
            return None
    
    def get_tsv_file(self, sample):
        """
        From the unzipped directory, locate and return the three files (tsv, vcf, oncomine tsv).
        or (None, None, None) if not found
        """
        temp_dir = os.path.join(self.MYELOSEQ_HOME,"temp")
        #Always start fresh
        if os.path.exists(temp_dir):
            shutil.rmtree(temp_dir)
        os.makedirs(temp_dir, exist_ok=True)
        # os.makedirs(temp_dir, exist_ok=True)
        temp_zip = self.download_zip(sample)
        print(f"temp zip is {temp_zip}")
        # Step 1: unzip temp.zip into temp_dir
        with zipfile.ZipFile(temp_zip, 'r') as z:
            z.extractall(temp_dir)

        # Step 2: find nested zip file inside temp_dir
        nested_zip = None
        for root, _, files in os.walk(temp_dir):
            for f in files:
                if f.endswith(".zip"):
                    nested_zip = os.path.join(root, f)
                    break
            if nested_zip:
                print(f"Copying files {nested_zip} into {self.DEST_PATH}")
                shutil.copyfile(nested_zip, os.path.join(self.DEST_PATH, "downloads", os.path.basename(nested_zip)))
                break
        if not nested_zip:
            raise FileNotFoundError("No nested zip found in temp.zip")

        # Step 3: unzip the nested zip
        nested_dir = os.path.join(temp_dir, "nested")
        os.makedirs(nested_dir, exist_ok=True)
        print(f"Made the nexted directory {nested_dir}")
        with zipfile.ZipFile(nested_zip, 'r') as z:
            z.extractall(nested_dir)

        # Step 4: find the *subdirectory* under "Variants"
        variants_dir = None
        target_subdir = None
        for root, dirs, _ in os.walk(nested_dir):
            if os.path.basename(root) == "Variants":
                if dirs:
                    # assume only one target directory inside Variants
                    target_subdir = os.path.join(root, dirs[0])
                    print(target_subdir)
                break
        if not target_subdir:
            raise FileNotFoundError("No subdirectory under Variants found")

        # Step 5: copy that subdir to downloads_dir
        target_dir = self.VAR_HOME
        dest_path = os.path.join(self.VAR_HOME, os.path.basename(target_subdir))
        if os.path.exists(dest_path):
            shutil.rmtree(dest_path)
        shutil.copytree(target_subdir, dest_path)
        # Step 6: clean up
        os.remove(temp_zip)
        shutil.rmtree(temp_dir)

        print(f"Saved directory {target_subdir} to {target_dir}")

        sample_pair=os.path.basename(target_subdir)
        file_path = os.path.join(self.VAR_HOME,sample_pair)
        return glob.glob(os.path.join(file_path, "%s*-full.tsv" % sample_pair))[0],\
            glob.glob(os.path.join(file_path, "%s*_Non-Filtered_*.vcf" %sample_pair))[0], \
            glob.glob(os.path.join(file_path, "%s*_Non-Filtered_*-oncomine.tsv" % sample_pair))[0]
# adding BAM downloading 
    def download_bam_file(self, url: str, sample: str, run_id: str, chip_number: int):
        """
        Download a BAM file from the given inputBam URL and save it as {sample_name}.bam.
        """
        headers = {
            "Content-Type": "application/x-www-form-urlencoded",
            "auth": self.TOKEN,
            "Connection": "close"
        }
        folder_name = f"{run_id}-{chip_number}"
        run_path = os.path.join(self.BAM_DIR, folder_name)
        os.makedirs(run_path, exist_ok=True) 

        raw_bam_name = url.rsplit("/", 1)[-1]

        if not raw_bam_name.endswith(".bam"):
            raise ValueError(f"URL does not point to a .bam file: {raw_bam_name}")
        
        if not raw_bam_name.startswith("IonXpress"):
            raise ValueError(f"BAM ID must start with 'IonXpress': {raw_bam_id}")
        
        raw_bam_id = raw_bam_name[:-len("_rawlib.bam")]
        out_path = os.path.join(run_path, f"{raw_bam_id}_{sample}.bam")
        
        try:
            with requests.get(url, headers=headers, stream=True, verify=False, timeout=600) as r:
                r.raise_for_status()
                print(f"Downloading {sample} BAM files")
                with open(out_path, "wb") as f:
                    for chunk in r.iter_content(chunk_size=8192):
                        if chunk:
                            f.write(chunk)
            return out_path
        except requests.RequestException as e:
            print(f"Failed to download {sample}: {e}")
            return None

    def index_bam(self, bam_path):
        """Generate a .bai index for IGV viewing."""
        bai_path = bam_path + ".bai"

        subprocess.run(["samtools", "index", bam_path, bai_path], check=True)
        return bai_path

    def qc_inputs_dir(self, run_id):
        """Directory for this run's QC files: QC_INPUTS_DIR/<run_id>."""
        if not self.QC_INPUTS_DIR:
            return None
        try:
            base = self.QC_INPUTS_DIR.format(run_id=run_id)
        except (IndexError, KeyError, ValueError):
            logger.error("QC_INPUTS_DIR is not a usable path: %s", self.QC_INPUTS_DIR)
            return None
        if os.path.basename(os.path.normpath(base)) == str(run_id):
            return base
        return os.path.join(base, str(run_id))

    def prepare_sample_qc(self, sample, run_id):
        """Write one sample's QC inputs. A failure is logged and does not stop the run."""
        out_dir = self.qc_inputs_dir(run_id)
        if not out_dir:
            return None
        try:
            # Imported here so a missing pdftotext stack cannot block reporting
            # while QC_INPUTS_DIR is still unset.
            from prepare_qc_inputs import prepare_case
            return prepare_case(
                self.HOST,
                self.TOKEN,
                str(sample),
                out_dir,
                rewrite_from="https://DPZNKD3:443",
                rewrite_to="https://%s" % self.HOST,
            )
        except Exception as e:
            logger.error("QC input prep failed for %s: %s", sample, e)
            return None

    def fetch_and_download_bams(self, sample: str, run_id: str, chip_number: int):
        """
        Fetch inputBam links for an analysis and download the BAM files.
        
        Returns a dict mapping sampleName -> bam_path.
        """
        analysis= self.get_download_link(sample)[1]
        results = {}
        url = f"https://{self.HOST}/api/v1/getAssociatedBamfiles"
        params = {"name": analysis, "type": "analysis"}
        headers = {"Content-Type": "application/x-www-form-urlencoded", "Authorization": self.TOKEN}
        
        try:
            resp = requests.get(url, headers=headers, params=params, verify=False, timeout=120)
            resp.raise_for_status()
            data = resp.json()
            
            for item in data:
                for sample in item.get("sampleDetails", []):
                    if sample.get("sampleRole") != "dna":
                        continue

                    sample_name = sample.get("sampleName")
                    input_bams = sample.get("inputBam", [])
                    if input_bams:
                        bam_url = input_bams[0]  # usually one inputBam
                        bam_url = bam_url.replace(
            "https://DPZNKD3:443", f"https://{self.HOST}", 1)
                        downloaded_bam = self.download_bam_file(bam_url, sample_name, run_id, chip_number)
                        # generate bai
                        if downloaded_bam:
                            print(f"Indexing BAM for {sample_name}")
                            downloaded_bai = self.index_bam(downloaded_bam)
                            qc_dir = self.qc_inputs_dir(run_id)
                            if qc_dir:
                                try:
                                    # Imported here so a missing BAM QC module cannot
                                    # block reporting while QC_INPUTS_DIR is still unset.
                                    from prepare_bam_qc import write_bam_qc
                                    write_bam_qc(downloaded_bam, qc_dir, sample=sample_name)
                                except (Exception, SystemExit) as e:
                                    # write_bam_qc raises SystemExit for a bad BAM.
                                    # Log it and keep the downloaded BAM.
                                    logger.error("BAM QC failed for %s: %s", sample_name, e)
                        else:
                            downloaded_bai = None

                        results[sample_name] = {
                            "bam": downloaded_bam,
                            "bai": downloaded_bai
                        } # return this simply for debugging in future 
            return results
        
        except requests.RequestException as e:
            print(f"Error fetching input BAMs: {e}")
            return {}


    def clean_up(self):
        rm_downloads_cmd = 'rm -f %s/*.zip' % os.path.join(self.DEST_PATH, "downloads")
        os.system(rm_downloads_cmd)

    def copy_report_csvs(self, run_id):
        """Copy every CSV currently in the worker directory to the run reports folder."""
        script_dir = self.MYELOSEQ_HOME
        dest = os.path.join(self.DEST_PATH, "reports/%s" % run_id)
        os.system('mkdir -p %s' % dest)
        logger.info("Copying CSV reports over to the Z drive")
        csv_cp_cmd = 'cp -f %s %s' % (os.path.join(script_dir,"*.csv"), dest)
        os.system(csv_cp_cmd)

    def copy_tables(self, run_id):
        script_dir = self.MYELOSEQ_HOME
        dest = os.path.join(self.DEST_PATH, "reports/%s" % run_id)
        os.system('mkdir -p %s' % dest)
        logger.info("Copying the report over to the Z drive")
        self.copy_report_csvs(run_id)
        cp_cmd = 'cp -f %s %s' % (os.path.join(script_dir, "%s.xlsx" % run_id), dest)
        os.system(cp_cmd)
        sc_cp_cmd = 'cp -f %s %s' % (os.path.join(script_dir,"sc_filtered_variants.tsv"),
                                    os.path.join(dest, "%s_SC_Variants.tsv" % run_id))
        os.system(sc_cp_cmd)
        if os.path.exists(os.path.join(script_dir,"sc2_filtered_variants.tsv")):
            sc2_cp_cmd = 'cp -f %s %s' % (os.path.join(script_dir,"sc2_filtered_variants.tsv"),
                                        os.path.join(dest, "%s_SC2_Variants.tsv" % run_id))
            os.system(sc2_cp_cmd)

    def generate_qc_plots(self, run_id):
        script_dir = self.MYELOSEQ_HOME
        rscript1 = os.path.join(script_dir, "MyeloSeq-QC-plot.R")
        rscript2 = os.path.join(script_dir, "development_script_chrX_coverage.R")
        logger.info("Generating QC plots...")
        QC_plot_cmd = ["Rscript", rscript1, self.MYELOSEQ_HOME]
        chrX_plot_cmd = ["Rscript", rscript2, run_id, self.conf_file]
        plot_error = None
        try:
            subprocess.run(QC_plot_cmd, check=True)
        except Exception as e:
            logger.error(str(e))
            plot_error = e
        try:
            subprocess.run(chrX_plot_cmd, check=True)
        except Exception as e:
            logger.error(str(e))
            plot_error = e
        if plot_error:
            raise plot_error

    def copy_qc_plots(self, run_id):
        script_dir = self.MYELOSEQ_HOME
        dest = os.path.join(self.DEST_PATH, "reports/%s" % run_id)
        os.system('mkdir -p %s' % dest)
        logger.info("Copying the QC plots over to the Z drive...")
        plot_cp_cmd = 'cp -f %s %s' % (os.path.join(script_dir,"*.pdf"), dest)
        os.system(plot_cp_cmd)

    def copy_dropouts(self, run_id):
        script_dir = self.MYELOSEQ_HOME
        dest = os.path.join(self.DEST_PATH, "reports/%s" % run_id)
        os.system('mkdir -p %s' % dest)
        if os.path.exists(os.path.join(script_dir,"%s-dropouts.html" % run_id)):
            html_cmd = 'cp -f %s %s' % (os.path.join(script_dir,"%s-dropouts.html" % run_id), dest)
            os.system(html_cmd)

    def copy_files(self, run_id):
        # copy variant tsv/vcf files over to the Z drive
        logger.info("Copying variant files over to the Z drive")
        if os.path.exists(os.path.join(self.DEST_PATH, "downloads/%s" % run_id)):
            rm_cmd = 'rm -rf %s' % os.path.join(self.DEST_PATH, "downloads/%s" % run_id)
            os.system(rm_cmd)

        cp_var_cmd = 'cp -r %s %s' % (self.VAR_HOME,
                                    os.path.join(self.DEST_PATH, "downloads/%s" % run_id))
        os.system(cp_var_cmd)

        rm_var_cmd = 'rm -rf %s/*' % self.VAR_HOME
        os.system(rm_var_cmd)

        rm_outfiles_cmd = 'rm -f %s/*.csv %s/*.pdf %s/*.xlsx %s/*.tsv %s/*.html' % (
            self.MYELOSEQ_HOME, self.MYELOSEQ_HOME, self.MYELOSEQ_HOME,
            self.MYELOSEQ_HOME, self.MYELOSEQ_HOME)
        os.system(rm_outfiles_cmd)

        self.clean_up()

    def write_to_excel(self, df):
        try:
            df = df.fillna("")
            run_id = df.iloc[0,0]
            logger.info("run ID: %s"%run_id)
            # Create a Pandas XlsxWriter engine.
            writer = pd.ExcelWriter(os.path.join(self.MYELOSEQ_HOME,"%s.xlsx"%run_id), engine='xlsxwriter')
            df.to_excel(writer, sheet_name='DNA', index=False)
            workbook = writer.book

            # Light red fill with dark red text.
            format11 = workbook.add_format({'bg_color': '#FFC7CE',
                                           'font_color': '#9C0006'})

            # Light yellow fill with dark yellow text.
            format22 = workbook.add_format({'bg_color': '#FFEB9C',
                                           'font_color': '#9C6500'})

            # Green fill with dark green text.
            format33 = workbook.add_format({'bg_color': '#C6EFCE',
                                           'font_color': '#006100'})

            worksheet = writer.sheets['DNA']

            # Add some cell formats.
            format1 = workbook.add_format({'num_format': '#,##0.00'})
            format2 = workbook.add_format({'num_format': '0%'})

            # Define the formats
            format6 = workbook.add_format({'bg_color': '#B9D3EE', 'border_color': '#BFBFBF', 'border': 1})  # dark blue
            format4 = workbook.add_format({'bg_color': '#FFFFFF', 'border_color': '#BFBFBF', 'border': 1})  # white
            format5 = workbook.add_format({'bg_color': '#E5F8F3', 'border_color': '#BFBFBF', 'border': 1})  # light green
            format3 = workbook.add_format({'bg_color': '#DBE8F0', 'border_color': '#BFBFBF', 'border': 1})  # light blue

            for row in range(1, df.shape[0] + 1):
                worksheet.write(row, 0, df.iloc[row-1, 0], format5)

            print (list(self.nyu_myeloseq_50genes['NYU.Myeloid']))
            print(list(self.myeloseq_68genes['Oncomine.Myeloid']))

            # Set the color for the starting row
            current_color = 'Dark'
            # Format the 1st row

            for column in range(1, df.shape[1]):  # format the first 2 columns
                worksheet.write(1, column, df.iloc[0, column], format3)

            # Start formatting from the 2nd row until the end of the df
            for row in range(2,df.shape[0]+1):
                # if the id of the row is the same as the id of the previous row
                if df.iloc[row - 1, 1] == df.iloc[row - 2, 1]:
                    if current_color == 'Dark':
                        sample_format = format3
                    elif current_color == 'Light':
                        sample_format = format4
                    for column in range(1, df.shape[1]):  # format the first 2 columns
                        worksheet.write(row, column, df.iloc[row - 1, column], sample_format)
                # if it's different than that of the previous row switch the colors
                else:
                    if current_color == 'Dark':
                        current_color = 'Light'
                    elif current_color == 'Light':
                        current_color = 'Dark'
                    for column in range(1, df.shape[1]):  # format the first 2 columns
                        worksheet.write(row, column, df.iloc[row - 1, column],
                                        format3 if current_color == 'Dark' else format4)
            # Set the column width and format.
            worksheet.set_column('B:B', 22, format1)
            worksheet.set_column('D:D', 18, format1)
            worksheet.set_column('N:N', 18, format1)
            worksheet.set_column('P:P', 18, format1)

            # Set the format but not the column width.
            worksheet.set_column('L:L', None, format2)

            for row in range(1, df.shape[0] + 1):
                if df.iloc[row-1, 5] != 'FUSION' and df.iloc[row-1, 4] != 'NA':
                    print(df.iloc[row - 1, 4], df.iloc[row - 1, 5])
                    if df.iloc[row-1, 4] in list(self.nyu_myeloseq_50genes['NYU.Myeloid']):
                        worksheet.write(row, 4, df.iloc[row - 1, 4], format33)
                    elif df.iloc[row-1, 4] in list(self.myeloseq_68genes['Oncomine.Myeloid']):
                        worksheet.write(row, 4, df.iloc[row-1, 4], format22)
                    else:
                        worksheet.write(row, 4, df.iloc[row-1, 4], format11)

            # Close the Pandas Excel writer and output the Excel file.
            writer.close()
        except:
            raise

    def get_vcf_fusion_key(self, row):
        try:
            return row['ID'].split("_")[0]
        except Exception as e:
            return None

    def _load_fusion_nm(self, path):
        """Isoform id -> NM accession. Blank refseq values are omitted."""
        table = pd.read_csv(path, sep="\t", comment="#", dtype=str)
        table["refseq"] = table["refseq"].fillna("").str.strip()
        table = table.loc[table["refseq"].str.startswith("NM_")]
        return dict(zip(table["fusion"], table["refseq"]))

    def fusion_refseq(self, row):
        """Replace a fusion row's transcript with the panel NM. Other variant types are unchanged."""
        try:
            if row['type'] != 'FUSION':
                return row['transcript']
            nm = self.fusion_nm.get(row['fusion_key'], "")
            if isinstance(nm, str) and nm.startswith("NM_"):
                return nm
            return row['transcript']
        except Exception:
            return row['transcript'] if 'transcript' in row else None

    def get_tsv_fusion_key(self, row):
        try:
            if row['type'] == 'RNAExonVariant':
                if row['gene'] == 'EGFR|EGFR':
                    return 'EGFR-EGFR.E1E8.DelPositive.1'
                elif row['gene'] == 'MET|MET':
                    return 'MET-MET.M13M15'
            else:
                return row['# locus'].split("_")[1]
        except:
            return row['# locus']
    def get_fusion_read_counts(self, row):
        try:
            m = re.search(r'SVTYPE=([^;]*Fusion[^;]*);.*?READ_COUNT=([^;]+)', row['INFO'])
            return m.group(2)
        except:
            return 0

    def get_fusion_RPM(self, row):
        try:
            m = re.search(r'SVTYPE=([^;]*Fusion[^;]*);.*?RPM=([^;]+)', row['INFO'])
            return m.group(2)
        except:
            return 0

    def get_codon_letter(self, code):
        try:
            idx = self.codon_df.loc[self.codon_df['Codon'] == code].index
            return self.codon_df.iloc[idx]['Letter'].values[0]
        except:
            return None

    def get_codon_code(self, AA_change):
        try:
            return AA_change.replace("Ala", "A") \
                             .replace("Arg", "R") \
                             .replace("Asn", "N") \
                             .replace("Asp", "D") \
                             .replace("Cys", "C") \
                             .replace("Gln", "Q") \
                             .replace("Glu", "E") \
                             .replace("Gly", "G") \
                             .replace("His", "H") \
                             .replace("Ile", "I") \
                             .replace("Leu", "L") \
                             .replace("Lys", "K") \
                             .replace("Met", "M") \
                             .replace("Phe", "F") \
                             .replace("Pro", "P") \
                             .replace("Ser", "S") \
                             .replace("Thr", "T") \
                             .replace("Trp", "W") \
                             .replace("Tyr", "Y") \
                             .replace("Val", "V") \
                             .replace("Ter", "X")
        except:
            return AA_change

    def get_AA_Change(self, row):
        if isinstance(row['Amino Acid Change'], str):
            aa_change = row['Amino Acid Change'].split("|")[0]
            return self.get_codon_code(aa_change)
        else:
            return 'NA'

    def empty_row(self,row):
        try:
            if row['Type'] in ['SNV', 'INDEL'] and row['% Frequency'].astype(float) > 0:
                return False
            elif row['Type'] == 'RNAExonVariant':
                if row['Read Counts'] == 'NA' and row['Read/M'] == 'NA':
                    return True
                elif row['Genes'] in (['BRAF','EGFR']):
                    return True
                elif row['Read Counts'].isnull().values.any() or \
                    row['Read/M'].isnull().values.any():
                    return True
            elif row['Type'] in ['SNV', 'INDEL'] and str(row['Variant Effect']) == 'nan' \
                    and str(row['Transcript']) == 'nan' and str(row['Coding']) == 'nan':
                return True
            else:
                return False
        except:
            return False

    def select_gene(self, row):
        try:
            if row['type'] == 'FUSION':
                genes = row['gene'].split("|")
                exons = row['exon'].split("|")
                return "%s(%s)::%s(%s)" %(genes[0], exons[0], genes[1], exons[1])
            if row['gene'].endswith("|"):
                return row['gene'].replace("|","")
            elif not "|" in row['gene']:
                return row['gene']
            else:
                row_genes = row['gene'].strip().split("|")
                sel_gene = list(set(row_genes) & set(list(self.myeloseq_68genes['Oncomine.Myeloid'])))
                return sel_gene[0]
        except:
            return row['gene']

    def remove_function_bar(self, row):
        try:
            if row['function'].startswith("|") or row['function'].endswith("|"):
                return row['function'].replace("|", "")
            else:
                return row['function']
        except:
            return row['function']

    def get_location(self, row):
        try:
            return row['location'].split(":")[1]
        except:
            return row['location']
        
    def oncomine_in(self, row):
        try:
            value = row['Oncomine Variant Annotator v3.2']
            is_not_nan_and_has_length = pd.notna(value) and len(str(value)) > 0
            return is_not_nan_and_has_length
        except:
            return False

    def process_sample(self, args):
        sample, run_id, bar_code, logger = tuple(args)
        logger.info("start processing %s from %s"%(sample,run_id))
        filtered_tsv, filtered_vcf, oncomine_tsv = self.get_tsv_file(sample)
        print("tsv path is: ")
        print(filtered_tsv)
        print("vcf path is: ")
        print(filtered_vcf)
        if filtered_tsv:
            if filtered_vcf:
                try:
                    ion_fusions = pd.read_csv(filtered_vcf, sep="\t", skiprows=188)
                    ion_fusions = ion_fusions.loc[ion_fusions['FILTER'].isin(["PASS","."])]
                    ion_fusions['fusion_key'] = ion_fusions.apply(lambda x: self.get_vcf_fusion_key(x), axis=1)
                    ion_fusions['Read Counts'] = ion_fusions.apply(lambda x: self.get_fusion_read_counts(x), axis=1)
                    ion_fusions['Read/M'] = ion_fusions.apply(lambda x: self.get_fusion_RPM(x), axis=1)
                    ion_fusions['Read/M'] = ion_fusions['Read/M'].astype(float)
                    ion_fusions['Read/M'] = ion_fusions['Read/M'].apply(np.int64)
                    ion_fusions = ion_fusions[['fusion_key',"Read Counts","Read/M"]]
                    # print(ion_fusions.to_string())
                    ion_fusions = ion_fusions.loc[ion_fusions["Read Counts"].astype(int) >= 15]
                    print("ion fusions")
                    print (ion_fusions.to_string()) #EMPTY
                except Exception as e:
                    logger.error(str(e))
                    ion_fusions = None
            ion_variants = pd.read_csv(filtered_tsv, sep="\t", skiprows=2)

            # filters that are applied
            ion_variants = ion_variants.loc[(ion_variants['filter'].isin(['PASS','GAIN','.','LOSS'])) &
                                                            (~ion_variants['type'].isin(self.EXCL_CALLS))]
            ion_variants['tumor_AF'] = ion_variants.apply(lambda x: self.get_tumor_AF(x), axis=1)
            ion_variants['ExAC_info'] = ion_variants.apply(lambda x: self.get_ExAC_info(x), axis=1)
            ion_variants['DP'] = ion_variants.apply(lambda x: self.get_read_depth(x), axis=1)
            ion_variants['ExAC_AF'] = ion_variants.apply(lambda x: self.get_alt_maf(x), axis=1)
            if self._gnomad is not None:
                gnomad_cols = pd.DataFrame(
                    [self._gnomad.annotate(l, r, g) for l, r, g in
                     zip(ion_variants['# locus'], ion_variants['ref'], ion_variants['genotype'])],
                    index=ion_variants.index, columns=self.GNOMAD_COLS + ['gnomAD_filter_AF', 'gnomAD_match'])
                ion_variants = pd.concat([ion_variants, gnomad_cols], axis=1)
                # calls gnomAD cannot match exactly (mostly MNV/complex) keep the ExAC filter
                ion_variants['MAF'] = ion_variants['gnomAD_filter_AF'].where(
                    ion_variants['gnomAD_filter_AF'].notna(), ion_variants['ExAC_AF'])
            else:
                ion_variants['MAF'] = ion_variants['ExAC_AF']
            ion_variants['HS'] = ion_variants.apply(lambda x: "yes" if self.is_hotspot(x) else "", axis=1)
            ion_variants['artifact'] = ion_variants.apply(lambda x: self.is_artifact(x), axis=1)
            ion_variants['function'] = ion_variants.apply(lambda x: self.remove_function_bar(x), axis=1)
            ion_variants['splice_site'] = ion_variants.apply(lambda x: self.get_location(x), axis=1)
            ion_variants['MNV'] = ion_variants.apply(lambda x: "MNV" if self.is_mnv(x) else "", axis=1)
            #change
            ion_variants['ONCOIN'] = ion_variants.apply(lambda x: "in" if self.oncomine_in(x) else "", axis=1)
            ion_variants_snv = ion_variants.loc[ ((ion_variants['HS'] == 'yes') | (ion_variants['type'] == 'FLT3ITD') |
                                    ((ion_variants['type'].isin(self.VAR_TYPES))
                                    & ((ion_variants['function'].isin(self.INCL_FUNCS)) | (ion_variants['splice_site'].isin(self.LOCATIONS)))
                                    & ((ion_variants['MAF'].isnull()) |(ion_variants['MAF'].astype(float) <= 0.01))
                                    & (~ion_variants['artifact']))) | (ion_variants['ONCOIN'] == 'in')]
            ion_variants_snv = ion_variants_snv.reset_index(drop=True)
            ion_variants_snv_new = ion_variants_snv.loc[((((ion_variants_snv['HS'] == 'yes') | (ion_variants_snv['ONCOIN'] == 'in')) &
                                                      (ion_variants_snv['tumor_AF'].astype(float) >= 1)) |
                                                     (ion_variants_snv['tumor_AF'].astype(float) >= 3))]

            ion_variants_fusion = ion_variants.loc[ion_variants['type'] == 'FUSION']
            ion_variants = pd.concat([ion_variants_snv_new, ion_variants_fusion], ignore_index=True)
            ion_variants['fusion_key'] = ion_variants.apply(lambda x: self.get_tsv_fusion_key(x), axis=1)
            ion_variants['transcript'] = ion_variants.apply(lambda x: self.fusion_refseq(x), axis=1)
            #select oncomine genes
            ion_variants['gene'] = ion_variants.apply(lambda x: self.select_gene(x), axis=1)
            ion_variants['# locus'] = ion_variants.apply(lambda x: self.rename_locus(x), axis=1)
            #ion_variants['anno_key'] = ion_variants.apply(lambda x: "%s:%s"%(x['gene'],x['# locus']),axis=1)
            ion_variants['anno_key'] = ion_variants.apply(lambda x: "%s:%s:%s"%(x['gene'],x['# locus'],x['protein']),axis=1)

            if not sample.startswith("NC-DNA") or not sample.startswith("NTC-DNA") or not sample.startswith("SC-DNA"):
                ion_variants = ion_variants.loc[~((ion_variants['gene'] == 'CBL') &
                                                  (ion_variants['# locus'] == 'chr11:119149355')
                                                  & (ion_variants['type'] == "INDEL") &
                                                  (ion_variants['genotype'] == "TATGATGATGATGATGATGA/TATGATGATGATGATGA") &
                                                 (ion_variants['tumor_AF'].astype(float) >= 0.03) )]
                ion_variants = ion_variants.loc[~((ion_variants['gene'] == 'SH2B3') &
                                                  (ion_variants['# locus'].isin(['chr12:111885351','chr12:111885350'])))]
                ion_variants = ion_variants.loc[~( (ion_variants['type'].isin(["SNV","FLT3ITD"])) &(ion_variants['genotype'] == "C/C") & ( ion_variants['gene'].isin(['ASXL1','FLT3'])))]
            if ion_variants.empty:
                return pd.DataFrame({"Run": run_id, "Sample": sample, "Barcode": bar_code,
                                                   "Locus": 'negative', "Genes": 'NA', "Type": 'NA',
                                                   "Exon": 'NA', "Transcript": 'NA', "Coding": 'NA',
                                                   "Variant Effect": 'NA', 'Genotype': 'NA',
                                                   "% Frequency": "NA", "ExAC_AF": 'NA', "Amino Acid Change": 'NA',
                                                   "Read Counts": 'NA', "Read/M": 'NA', "AMAF": 'NA', "GMAF": 'NA',
                                                    "EMAF": 'NA',"HS":"NA","Length":'NA','Coverage':'NA','REF/ALT':'NA','Oncomine Variant Annotator v3.2':'NA'},
                                                  index=[0])

            ion_variants.insert(0, "Run", run_id)
            ion_variants.insert(1, "Sample", sample)
            ion_variants.insert(2, "Barcode", bar_code)

            print("Before filters are applied")
            print(ion_variants.head(3).to_string())
            if not ion_fusions.empty:
                ion_variants = ion_variants.merge(ion_fusions, left_on="fusion_key", right_on="fusion_key",how="left")
            else:
                ion_variants['Read Counts'] = 'NA'
                ion_variants['Read/M'] = 'NA'
            # split after the merge: merge renumbers the index and the AMAF/GMAF/EMAF assignment aligns on it
            ion_variants['REF/ALT'] = ion_variants.apply(lambda x: self.ref_alt_depth(x), axis=1)
            new = ion_variants['ExAC_info'].str.split(":", n=2, expand=True)

            ion_variants.drop(columns=['ExAC_info', 'go', '5000Exomes', 'hrun', 'drugbank',
                                               'fusion_presence', 'ratio_to_wild_type',
                                               'norm_count_within_gene', 'filter',
                                               'allele_coverage', 'allele_ratio', 'pvalue','dgv',
                                               'allele_frequency_%', 'MyVariantDefaultDb_hg19',
                                               'phylop', 'pfam', 'location', 'maf',
                                               'sift', 'polyphen', 'grantham', 'normalizedAlt',
                                               'NamedVariants'], inplace=True)

            ion_variants.rename(columns={'# locus': 'Locus', 'gene': 'Genes', 'exon': 'Exon',
                                'transcript': 'Transcript', 'genotype': 'Genotype',
                                'type': 'Type', 'coding': 'Coding', 'function': 'Variant Effect',
                                'ref': 'Ref', 'tumor_AF': '% Frequency','length':'Length',
                                'protein': 'Amino Acid Change', 'coverage': 'Coverage',
                                'exac': 'ExAC'},
                            inplace=True)
            ion_variants['AMAF'] = new[0]
            ion_variants["GMAF"] = new[1]
            ion_variants["EMAF"] = new[2]
            print("check point")
            print(ion_variants.to_string())
            # gnomAD columns go last so the column letters write_to_excel formats stay the same
            ion_variants = ion_variants[
                ["Run", "Sample", "Barcode", "Locus", "Genes", "Type", "Exon", "Transcript", "Coding", "Variant Effect", "Genotype",
                 "% Frequency", "ExAC_AF", "Amino Acid Change", "Read Counts", "Read/M", "AMAF", "GMAF", "EMAF","HS","Length","Coverage","REF/ALT",'Oncomine Variant Annotator v3.2']
                + (self.GNOMAD_COLS if self._gnomad is not None else [])]
            logger.info("%s processed"%sample)
            logger.info("After filters are applied")
            ion_variants = ion_variants.drop_duplicates(subset=['Sample','Barcode','Locus','Genes','Type','Coding'])  ### remove duplicates
            ion_variants['bad'] = ion_variants.apply(lambda x: self.empty_row(x), axis=1)
            ion_variants = ion_variants.loc[ion_variants['bad'] != 1]
            logger.info(ion_variants.head(3).to_string())
            ion_variants.drop(columns=['bad'], inplace=True)
            if ion_variants.empty:
                return pd.DataFrame({"Run": run_id, "Sample": sample, "Barcode": bar_code,
                                 "Locus": 'negative', "Genes": 'NA', "Type": 'NA',
                                 "Exon": 'NA', "Transcript": 'NA', "Coding": 'NA',
                                 "Variant Effect": 'NA', 'Genotype': 'NA',
                                 "% Frequency": "NA", "ExAC_AF": 'NA', "Amino Acid Change": 'NA',
                                 "Read Counts": 'NA', "Read/M": 'NA', "AMAF": 'NA', "GMAF": 'NA', "EMAF": 'NA',
                                 "HS": "NA","Length":"NA","Coverage":"NA","REF/ALT":"NA", "Oncomine Variant Annotator v3.2":"NA"},
                                index=[0])
            else:
                return ion_variants
        else:
            logger.warning("%s tsv file is not found or errors occur while processing the tsv"%sample)

    def rename_genes(self, row):
        try:
            if row['Type'] == 'FUSION':
                genes = row['Genes'].split("|")
                exons = row['Exon'].split(",")
                return "%s(%s) - %s(%s)" %(genes[0],exons[0],genes[1],exons[1])
            else:
                if row['Genes'].endswith("|"):
                    return row['Genes'].replace("|", "")
                else:
                    return row['Genes'].replace("|", ",")
        except:
            return row['Genes']

    def rename_locus(self, row):
        try:
            if row['type'] == 'FUSION':
                if "_" in row['# locus']:
                    return row['# locus'].split("_")[0]
            return row['# locus']
        except Exception as e:
            logger.error(str(e))
            return row['# locus']

    def reform(self, colname,row): # reform exons to remove any "|"
        try:
            if row[colname].endswith("|"):
                return row[colname].replace("|", "")
            else:
                return row[colname].replace("|", ",")
        except:
            return row[colname]
    #clean up transcripts, amino acide code - only keeps the transcript (NM_xxxx), select correcponsing code and aa change
    def clean_transcript(self, transcript_str, coding_str, aa_str):
        # Fusion rows already carry one NM and have no coding or protein string to align.
        if isinstance(transcript_str, str) and transcript_str.startswith('NM') and '|' not in transcript_str:
            if not isinstance(coding_str, str) or not isinstance(aa_str, str):
                return (transcript_str,
                        coding_str if isinstance(coding_str, str) else None,
                        aa_str if isinstance(aa_str, str) else None)
        if isinstance(transcript_str, str) and isinstance(coding_str, str) and isinstance(aa_str, str):
            transcript_splited = transcript_str.split("|")
            coding_splited = coding_str.split("|")
            aa_splited = aa_str.split("|")
            print(transcript_splited)
            print(coding_splited)
            nm_list = [s for s in transcript_splited if s.startswith('NM')]
            
            if not nm_list:  # If no strings start with 'NM'
                return None, None, None  # Return None for all the output
            
            selected_string = min(nm_list, key=len)  # Pick the shorter string - the shortest transcript naming
            selected_index = transcript_splited.index(selected_string)
            # Get the corresponding coding string based on the selected_index
            # If index is out of bounds for the coding_str, return None
            coding_selected = coding_splited[selected_index] if selected_index < len(coding_splited) else None
            aa_selected = aa_splited[selected_index] if selected_index < len(aa_splited) else None
            return selected_string, coding_selected, aa_selected
        else:
            return None, None, None

    def clean_exon(self, exon_str):
        if isinstance(exon_str, str):
            parts = exon_str.split("|")
            for part in parts:
                if part.isdigit():
                    return int(part)
        return None  

    def clean_exons(self, exons):
        # object dtype keeps whole exon numbers when a row (e.g. 'negative') has no exon
        return pd.Series([self.clean_exon(e) for e in exons], index=exons.index, dtype=object)

    def start(self):
        self.clean_up()
        RESULTS = list()
        try:
            ts = time()
            # read oncomine sample sheet
            logger.info(self.workbook)
            header = pd.read_excel(self.workbook, engine='openpyxl', sheet_name='DNA', nrows=1, skiprows=2)
            run_id = list(header.columns.values)[2].replace("-DNA","")
            # safety method to not run a repeated run in case network drive system issue
            if run_id in os.listdir(os.path.join(self.DEST_PATH, "reports")):
                logger.info(f"Run {run_id} already exists under reports directory, please check your record and rename previous run dir if intended to rerun.")
                return
            sample_sheet = pd.read_excel(self.workbook, engine='openpyxl', sheet_name='DNA', skiprows=5)
            sample_sheet = sample_sheet.dropna(subset=[sample_sheet.columns[0]], how='all')
            sample_sheet['sample_id'] = (
                sample_sheet['Accession #'].map(normalize_name) + "-" + sample_sheet['DNA #'].map(normalize_name)
            )
            logger.info(sample_sheet.to_string())  # shows headers with top 5 rows
            sc_sample_name = list(sample_sheet['sample_id'])[0]
            try:
                sc2_sample_name = list(filter(lambda x: "m2-Seraseq" in x, list(sample_sheet['sample_id'])))[0]
            except IndexError:
                sc2_sample_name = None
                print("No matches found for 'm2-Seraseq'")
            #sc2_sample_name = list(filter(lambda x: "m2-Seraseq" in x, list(sample_sheet['sample_id'])))[0]
            logger.info("SC sample: %s" %sc_sample_name)
            for sample, barcode in zip(list(sample_sheet['sample_id']), list(sample_sheet['Bar code'])):
                try:
                    sample = normalize_name(sample)
                    if sample == "" or sample == 'nan' or sample == 'nan-nan': continue
                    RESULTS.append(self.process_sample([sample,run_id,barcode,logging.getLogger(sample)]))
                except:
                    pass
            if RESULTS and len(RESULTS) > 0:
                df = pd.concat(RESULTS)
                # sample_df = df
                sc_df = df.loc[df['Sample'] == sc_sample_name]
                sc_df['Read Counts'] = sc_df.apply(lambda x: 'NA' if (x['Type'] == "SNV" or x['Type'] == "INDEL") else x['Read Counts'], axis=1)
                sc_df['Read/M'] = sc_df.apply(lambda x: 'NA' if (x['Type'] == "SNV" or x['Type'] == "INDEL") else x['Read/M'], axis=1)
                sc_df.to_csv(os.path.join(self.MYELOSEQ_HOME, "sc_filtered_variants.tsv"), index = False, sep = "\t")
                if sc2_sample_name is not None:
                    sc2_df = df.loc[df['Sample'] == sc2_sample_name]
                    if not sc2_df.empty:
                        sc2_df['Read Counts'] = sc2_df.apply(lambda x: 'NA' if (x['Type'] == "SNV" or x['Type'] == "INDEL") else x['Read Counts'], axis=1)
                        sc2_df['Read/M'] = sc2_df.apply(lambda x: 'NA' if (x['Type'] == "SNV" or x['Type'] == "INDEL") else x['Read/M'], axis=1)
                        sc2_df.to_csv(os.path.join(self.MYELOSEQ_HOME,"sc2_filtered_variants.tsv"), index = False, sep = "\t")
                sample_df = df.loc[~(df['Sample'].isin([sc_sample_name,sc2_sample_name]))]
                # sample_df.to_csv("sample_df.csv",index=False, sep=",")
                sample_df['Exon'] = self.clean_exons(sample_df['Exon'])
                logger.info(sample_df.to_string())
                #print("after exon cleaning")
                sample_df['Transcript'], sample_df['Coding'], sample_df['Amino Acid Change'] = zip(*sample_df.apply(lambda row: self.clean_transcript(row['Transcript'], row['Coding'], row['Amino Acid Change']), axis=1))
                logger.info(sample_df.to_string())
                self.write_to_excel(sample_df)
                add_df = sample_df.loc[~(sample_df['Sample'].str.contains("SC-DNA|NC-DNA"))]
                add_df = add_df.drop(columns=['Run','AMAF','GMAF','EMAF','ExAC_AF'])
                add_df['AA'] = add_df.apply(lambda x: self.get_AA_Change(x), axis=1)
                add_df['Read Counts'] = add_df.apply(lambda x: self.csv_fusion_count(x['Read Counts'], x['Type']), axis=1)
                add_df['Read/M'] = add_df.apply(lambda x: self.csv_fusion_count(x['Read/M'], x['Type']), axis=1)
                add_df = add_df.rename(columns={'Barcode':'BC','Variant Effect':'Variant.Effect','Amino Acid Change':'Amino.Acid.Change',
                                       '% Frequency':'Frequency','HS':'Info','Read Counts':'Read.Counts','Read/M':'Read.M'})
                add_df = add_df[['Sample','BC','Locus','Genes','Type','Exon','Transcript','Coding','Variant.Effect',
                                 'Genotype','Info','Length','Frequency','Amino.Acid.Change','AA','Coverage',
                                 'Read.Counts','Read.M','REF/ALT']]
                print(add_df.head(3).to_string())
                add_df.to_csv(os.path.join(self.MYELOSEQ_HOME,"%s.csv" % run_id), index=False, sep=",")
                self.copy_tables(run_id)
                step_errors = []
                try:
                    self.generate_qc_plots(run_id)
                except Exception as e:
                    logger.error(str(e))
                    step_errors.append(e)
                # QC CSVs are written during plot generation. Copy again so a
                # failure in that step still keeps whatever CSVs were produced.
                self.copy_report_csvs(run_id)
                self.copy_qc_plots(run_id)
                try:
                    self._dropout.workbook = self.workbook
                    self._dropout.start()
                except Exception as e:
                    logger.error(str(e))
                    step_errors.append(e)
                self.copy_dropouts(run_id)
                # Copy remaining files over to the share drive
                self.copy_files(run_id)
                qc_dir = self.qc_inputs_dir(run_id) if self.QC_INPUTS_DIR else None
                if qc_dir:
                    logger.info("Preparing Ion Reporter QC inputs in %s", qc_dir)
                elif not self.QC_INPUTS_DIR:
                    logger.info("QC_INPUTS_DIR is unset; skipping Ion Reporter QC input prep")
                for _, row in sample_sheet.iterrows():
                    sample = normalize_name(row.get("sample_id"))
                    chip_number = row.get("Chip #")

                    if not sample or sample.lower() == "nan" or sample == "nan-nan":
                        continue

                    if qc_dir:
                        self.prepare_sample_qc(sample, run_id)

                    try:
                        chip_number = int(chip_number)
                        logger.info("Downloading %s sample BAM (Chip %s)", sample, chip_number)
                        self.fetch_and_download_bams(sample, run_id, chip_number)
                    except Exception as e:
                        logger.error(f"Error processing sample {sample}: {e}")
                if step_errors:
                    raise step_errors[0]

            logger.info('Took %s seconds to process samples', time() - ts)

        except Exception as e:
             logger.error(str(e))
             raise
