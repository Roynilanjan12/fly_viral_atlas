import csv
import importlib.util
import json
import os
import subprocess
import tempfile
from collections import defaultdict

_bid_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "28_bulk_scRNA_virus_screening.py")
_bid_spec = importlib.util.spec_from_file_location("bulk_scRNA_virus_screening", _bid_path)
bid = importlib.util.module_from_spec(_bid_spec)
_bid_spec.loader.exec_module(bid)

# Portable paths relative to this script's directory
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INPUT_DIR = os.path.join(REPO_ROOT, "data", "bulk_scRNA_screening")
BASE_DIR = os.path.join(REPO_ROOT, "results", "bulk_scRNA_screening")
os.makedirs(BASE_DIR, exist_ok=True)

S5_DATA = os.path.join(INPUT_DIR, "S5_Data.tsv")
CACHE_FILE = os.path.join(INPUT_DIR, "biosample_full_metadata.json")
SCRNA_META = os.path.join(INPUT_DIR, "scRNA.csv")
SCRNA_COV = os.path.join(INPUT_DIR, "all_samples_coverage.tsv")

OUT_XLSX = os.path.join(BASE_DIR, "drosophila_bulk_scRNA_virus_counts.xlsx")

RPM_THRESHOLD = 100.0
MIN_READS_SAFEGUARD = 10

ANATOMICAL_ORDER = [
    "Head",
    "Brain / CNS",
    "Eye",
    "Ovary / Oocyte",
    "Testis",
    "Accessory gland",
    "Digestive tract / Gut",
    "Malpighian tubule",
    "Fat body",
    "Wing imaginal disc",
    "Imaginal discs (other)",
    "Carcass (body wall)",
    "Salivary gland",
    "Heart / Dorsal vessel",
    "Hemocytes",
]
TISSUE_RANK = {t: i for i, t in enumerate(ANATOMICAL_ORDER)}


def main():
    print("Loading BioSample metadata cache...")
    with open(CACHE_FILE, 'r', encoding='utf-8') as f:
        cache = json.load(f)

    # 1. Parse Bulk RNA-seq (S5_Data.tsv)
    print("Processing Bulk RNA-seq dissected tissue runs...")
    all_base_viruses = []
    seen_v = set()
    bulk_records = []
    virus_bp_100rpm = defaultdict(set)

    with open(S5_DATA, 'r', encoding='utf-8', errors='replace') as f:
        reader = csv.reader(f, delimiter='\t')
        header = next(reader)
        viral_col_indices = list(range(14, len(header)))
        col_to_virus = {}
        for idx in viral_col_indices:
            bv = bid.get_base_virus(header[idx])
            col_to_virus[idx] = bv
            if bv not in seen_v:
                seen_v.add(bv)
                all_base_viruses.append(bv)

        for row in reader:
            if not row:
                continue
            if 'melanogaster' not in row[4].lower() or 'rna-seq' not in row[7].lower():
                continue

            run = row[0].strip()
            study = row[1].strip()
            sample = row[2].strip()
            bs = cache.get(sample, {})
            cat, tissue, _ = bid.semantic_classify_bulk_sample(row, bs)
            if cat != 'Dissected Tissue':
                continue

            try:
                total_reads = int(round(float(row[10].replace(',', '').strip())))
            except ValueError:
                total_reads = 0
            if total_reads <= 0:
                continue

            v_reads = defaultdict(int)
            for idx in viral_col_indices:
                raw_val = row[idx].replace(',', '').strip() if idx < len(row) else '0'
                try:
                    cnt = int(float(raw_val))
                except ValueError:
                    cnt = 0
                if cnt > 0:
                    v_reads[col_to_virus[idx]] += cnt

            v_rpm = {}
            detected_100 = []
            tot_viral_reads = sum(v_reads.values())
            tot_viral_rpm = (tot_viral_reads / total_reads) * 1e6

            for bv in all_base_viruses:
                cnt = v_reads.get(bv, 0)
                rpm = (cnt / total_reads) * 1e6 if cnt > 0 else 0.0
                v_rpm[bv] = rpm
                if rpm >= RPM_THRESHOLD and cnt >= MIN_READS_SAFEGUARD:
                    detected_100.append(bv)
                    virus_bp_100rpm[bv].add(study)

            bulk_records.append({
                'BioProject': study,
                'Run_Accession': run,
                'BioSample': sample,
                'Tissue': tissue,
                'Total_Reads': total_reads,
                'Total_Viral_Reads': tot_viral_reads,
                'Total_Viral_RPM': round(tot_viral_rpm, 2),
                'Num_Viruses_ge100RPM': len(detected_100),
                'Detected_Viruses_ge100RPM': "; ".join(sorted(detected_100)) if detected_100 else "None",
                'v_reads': dict(v_reads),
                'v_rpm': v_rpm,
            })

    priority_front = ["Drosophila A virus (DAV)", "Nora"]
    pos_100_viruses = [
        v for v in sorted(virus_bp_100rpm.keys(), key=lambda x: (-len(virus_bp_100rpm[x]), x))
        if v not in priority_front
    ]
    pos_100_ordered = [v for v in priority_front if v in virus_bp_100rpm] + pos_100_viruses
    other_viruses = sorted([v for v in all_base_viruses if v not in set(pos_100_ordered)])
    all_viruses_ordered = pos_100_ordered + other_viruses

    bulk_records.sort(key=lambda r: (TISSUE_RANK.get(r['Tissue'], 99), r['BioProject'], r['Run_Accession']))
    bulk_pos_records = [r for r in bulk_records if r['Num_Viruses_ge100RPM'] > 0]
    bulk_pos_records.sort(key=lambda r: (TISSUE_RANK.get(r['Tissue'], 99), -r['Total_Viral_RPM'], r['BioProject'], r['Run_Accession']))

    # 2. Parse scRNA-seq (scRNA.csv + all_samples_coverage.tsv)
    print("Processing scRNA-seq dissected tissue runs...")
    cov_by_run = defaultdict(dict)
    with open(SCRNA_COV, 'r', encoding='utf-8') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            cov_by_run[r['Sample_SRR'].strip()][r['#rname'].strip()] = {
                'numreads': int(r['numreads']),
                'coverage': float(r['coverage']),
            }

    scrna_records = []
    with open(SCRNA_META, 'r', encoding='utf-8', errors='replace') as f:
        for row in csv.DictReader(f):
            run = row['Run'].strip()
            study = row['BioProject'].strip()
            sample = row['BioSample'].strip()
            cat, tissue, _ = bid.semantic_classify_scrna_sample(row)
            if cat != 'Dissected Tissue':
                continue

            try:
                bases = float(row.get('Bases', 0) or 0)
                avg_len = float(row.get('AvgSpotLen', 0) or 0)
                total_spots = int(round(bases / avg_len)) if avg_len > 0 else 0
            except ValueError:
                total_spots = 0
            if total_spots <= 0:
                continue

            run_cov = cov_by_run.get(run, {})
            dav = run_cov.get('DAV', {'numreads': 0, 'coverage': 0.0})
            nora = run_cov.get('Nora', {'numreads': 0, 'coverage': 0.0})

            dav_reads = dav['numreads']
            nora_reads = nora['numreads']
            dav_rpm = (dav_reads / total_spots) * 1e6
            nora_rpm = (nora_reads / total_spots) * 1e6

            detected_100 = []
            if dav_rpm >= RPM_THRESHOLD and dav_reads >= MIN_READS_SAFEGUARD:
                detected_100.append("Drosophila A virus (DAV)")
            if nora_rpm >= RPM_THRESHOLD and nora_reads >= MIN_READS_SAFEGUARD:
                detected_100.append("Nora")

            raw_meta_parts = [
                p for p in [
                    row.get('tissue', '').strip(),
                    row.get('Organism_part', '').strip(),
                    row.get('source_name', '').strip(),
                    row.get('cell_type', '').strip(),
                ] if p
            ]
            raw_meta_str = " | ".join(dict.fromkeys(raw_meta_parts))

            scrna_records.append({
                'BioProject': study,
                'Run_Accession': run,
                'BioSample': sample,
                'Assay_Type': row.get('Assay Type', '').strip(),
                'Library_Source': row.get('LibrarySource', '').strip(),
                'Raw_Tissue_Metadata': raw_meta_str,
                'Tissue': tissue,
                'Total_Spots_Est': total_spots,
                'DAV_Reads': dav_reads,
                'DAV_RPM': round(dav_rpm, 2),
                'DAV_Coverage_Pct': round(dav['coverage'], 2),
                'Nora_Reads': nora_reads,
                'Nora_RPM': round(nora_rpm, 2),
                'Nora_Coverage_Pct': round(nora['coverage'], 2),
                'Num_Viruses_ge100RPM': len(detected_100),
                'Detected_Viruses_ge100RPM': "; ".join(detected_100) if detected_100 else "None",
            })

    scrna_records.sort(key=lambda r: (TISSUE_RANK.get(r['Tissue'], 99), r['BioProject'], r['Run_Accession']))
    scrna_pos_records = [r for r in scrna_records if r['Num_Viruses_ge100RPM'] > 0]
    scrna_pos_records.sort(
        key=lambda r: (TISSUE_RANK.get(r['Tissue'], 99), -(r['DAV_RPM'] + r['Nora_RPM']), r['BioProject'], r['Run_Accession'])
    )

    def write_bulk_tsv(path, records, virus_list):
        base_cols = [
            "BioProject", "Run_Accession", "BioSample", "Tissue",
            "Total_Reads", "Total_Viral_Reads", "Total_Viral_RPM",
            "Num_Viruses_ge100RPM", "Detected_Viruses_ge100RPM"
        ]
        viral_cols = []
        for v in virus_list:
            viral_cols.append(f"{v} (Reads)")
            viral_cols.append(f"{v} (RPM)")
        with open(path, 'w', newline='', encoding='utf-8') as f:
            w = csv.writer(f, delimiter='\t')
            w.writerow(base_cols + viral_cols)
            for r in records:
                out = [
                    r['BioProject'], r['Run_Accession'], r['BioSample'], r['Tissue'],
                    r['Total_Reads'], r['Total_Viral_Reads'], f"{r['Total_Viral_RPM']:.2f}",
                    r['Num_Viruses_ge100RPM'], r['Detected_Viruses_ge100RPM']
                ]
                for v in virus_list:
                    out.append(r['v_reads'].get(v, 0))
                    out.append(f"{r['v_rpm'].get(v, 0.0):.2f}")
                w.writerow(out)

    def write_scrna_tsv(path, records):
        cols = [
            "BioProject", "Run_Accession", "BioSample", "Assay_Type", "Library_Source",
            "Raw_Tissue_Metadata", "Tissue", "Total_Spots_Est",
            "DAV_Reads", "DAV_RPM", "DAV_Coverage_Pct",
            "Nora_Reads", "Nora_RPM", "Nora_Coverage_Pct",
            "Num_Viruses_ge100RPM", "Detected_Viruses_ge100RPM"
        ]
        with open(path, 'w', newline='', encoding='utf-8') as f:
            w = csv.writer(f, delimiter='\t')
            w.writerow(cols)
            for r in records:
                w.writerow([r[c] for c in cols])

    with tempfile.TemporaryDirectory() as tmpdir:
        p_bulk_all = os.path.join(tmpdir, "bulk_all.tsv")
        p_scrna_all = os.path.join(tmpdir, "scrna_all.tsv")
        p_bulk_100 = os.path.join(tmpdir, "bulk_100.tsv")
        p_scrna_100 = os.path.join(tmpdir, "scrna_100.tsv")
        r_script = os.path.join(tmpdir, "make_xlsx.R")

        write_bulk_tsv(p_bulk_all, bulk_records, all_viruses_ordered)
        write_scrna_tsv(p_scrna_all, scrna_records)
        write_bulk_tsv(p_bulk_100, bulk_pos_records, pos_100_ordered)
        write_scrna_tsv(p_scrna_100, scrna_pos_records)

        r_code = f'''
suppressPackageStartupMessages({{
  library(openxlsx)
  library(readr)
}})

bulk_all  <- as.data.frame(read_tsv("{p_bulk_all}", show_col_types = FALSE))
scrna_all <- as.data.frame(read_tsv("{p_scrna_all}", show_col_types = FALSE))
bulk_100  <- as.data.frame(read_tsv("{p_bulk_100}", show_col_types = FALSE))
scrna_100 <- as.data.frame(read_tsv("{p_scrna_100}", show_col_types = FALSE))

wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10, fontName = "Calibri")

header_style <- createStyle(
  fontColour = "#FFFFFF", fgFill = "#1F3864",
  halign = "center", valign = "center",
  textDecoration = "bold", wrapText = TRUE,
  border = "Bottom", borderColour = "#0F1E36"
)
int_style <- createStyle(numFmt = "#,##0", halign = "right")
dec_style <- createStyle(numFmt = "#,##0.00", halign = "right")
text_style <- createStyle(halign = "left")

add_formatted_sheet <- function(wb, sheet_name, df, tab_colour) {{
  addWorksheet(wb, sheet_name, tabColour = tab_colour)
  writeData(wb, sheet_name, df, headerStyle = header_style, keepNA = FALSE)
  freezePane(wb, sheet_name, firstRow = TRUE)
  addFilter(wb, sheet_name, rows = 1, cols = seq_len(ncol(df)))
  setRowHeights(wb, sheet_name, rows = 1, heights = 28)

  n_rows <- nrow(df)
  col_names <- colnames(df)
  if (n_rows > 0) {{
    int_cols <- grep("(_Reads$|\\\\(Reads\\\\)$|Total_Reads|Total_Spots_Est|Num_Viruses)", col_names)
    dec_cols <- grep("(_RPM$|\\\\(RPM\\\\)$|_Pct$)", col_names)
    txt_cols <- setdiff(seq_len(ncol(df)), union(int_cols, dec_cols))

    if (length(int_cols) > 0) {{
      addStyle(wb, sheet_name, int_style, rows = 2:(n_rows + 1), cols = int_cols, gridExpand = TRUE, stack = TRUE)
    }}
    if (length(dec_cols) > 0) {{
      addStyle(wb, sheet_name, dec_style, rows = 2:(n_rows + 1), cols = dec_cols, gridExpand = TRUE, stack = TRUE)
    }}
    if (length(txt_cols) > 0) {{
      addStyle(wb, sheet_name, text_style, rows = 2:(n_rows + 1), cols = txt_cols, gridExpand = TRUE, stack = TRUE)
    }}
  }}

  widths <- vapply(seq_len(ncol(df)), function(j) {{
    cn <- col_names[j]
    vals <- as.character(df[[j]])
    vals <- vals[!is.na(vals)]
    max_val_len <- if (length(vals) > 0) max(nchar(vals)) else 0
    w <- max(min(nchar(cn), 22), min(max_val_len, 32)) + 3
    max(11, min(w, 34))
  }}, numeric(1))
  setColWidths(wb, sheet_name, cols = seq_len(ncol(df)), widths = widths)
}}

add_formatted_sheet(wb, "Bulk_RNAseq_All",      bulk_all,  "#2F5597")
add_formatted_sheet(wb, "scRNAseq_All",         scrna_all, "#2E75B6")
add_formatted_sheet(wb, "Bulk_RNAseq_ge100RPM", bulk_100,  "#C55A11")
add_formatted_sheet(wb, "scRNAseq_ge100RPM",    scrna_100, "#548235")

saveWorkbook(wb, "{OUT_XLSX}", overwrite = TRUE)
cat("Saved Excel workbook successfully to: {OUT_XLSX}\\n")
'''
        with open(r_script, 'w', encoding='utf-8') as f:
            f.write(r_code)

        subprocess.run(["Rscript", r_script], check=True)


if __name__ == '__main__':
    main()
