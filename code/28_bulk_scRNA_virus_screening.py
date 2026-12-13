import csv
import json
import os
import re
from collections import defaultdict

# Portable paths relative to this script's directory
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INPUT_DIR = os.path.join(REPO_ROOT, "data", "bulk_scRNA_screening")
BASE_DIR = os.path.join(REPO_ROOT, "results", "bulk_scRNA_screening")
os.makedirs(BASE_DIR, exist_ok=True)

S5_DATA = os.path.join(INPUT_DIR, "S5_Data.tsv")
CACHE_FILE = os.path.join(INPUT_DIR, "biosample_full_metadata.json")
SCRNA_META = os.path.join(INPUT_DIR, "scRNA.csv")
SCRNA_COV = os.path.join(INPUT_DIR, "all_samples_coverage.tsv")

SUMMARY_TSV = os.path.join(BASE_DIR, "drosophila_tissue_virus_bioprojects_integrated_100RPM.tsv")
TISSUE_TOTALS_TSV = os.path.join(BASE_DIR, "drosophila_tissue_totals_integrated_100RPM.tsv")
LONG_TSV = os.path.join(BASE_DIR, "drosophila_tissue_virus_detections_long_integrated_100RPM.tsv")

SCRNA_VIRUS_MAP = {
    "DAV": "Drosophila A virus (DAV)",
    "Nora": "Nora",
}
SCRNA_ASSAYED_VIRUSES = set(SCRNA_VIRUS_MAP.values())
RPM_THRESHOLD = 100.0
MIN_READS_SAFEGUARD = 10  # prevents 1-2 read artifacts in ultra-shallow (<10k read) libraries


def get_base_virus(col_name):
    v = col_name.strip()
    if re.match(r'^Bloomfield Virus', v): return "Bloomfield virus"
    if re.match(r'^(TorreyPinesVirus|TorryePines cfReoviridae)', v): return "Torrey Pines virus"
    if re.match(r'^FlavilikeVirus', v): return "Flavi-like virus"
    if re.match(r'^Partitiviridae', v): return "Partitiviridae-like virus"
    if re.match(r'^American Noda Virus', v): return "American nodavirus"
    if re.match(r'^FHV RNA', v): return "Flock House virus (FHV)"
    if re.match(r'^DXV [AB]$', v): return "Drosophila X virus (DXV)"
    if re.match(r'^Dmel Birnavirus [AB]$', v): return "Dmel birnavirus"
    if re.match(r'^Dimm DXV like [AB]$', v): return "Dimm DXV-like virus"
    if re.match(r'^Dansoman Virus', v): return "Dansoman virus"
    if re.match(r'^CraigiesHill Virus', v): return "Craigies Hill virus"
    if v == 'DAV': return "Drosophila A virus (DAV)"
    if v == 'DCV': return "Drosophila C virus (DCV)"
    if v == 'DMelSV': return "Drosophila melanogaster sigma virus (DMelSV)"
    if v == 'GalbutVirus 1': return "Galbut virus"
    if v == 'SRR060833 SRR060834 Partial Densovirus PolyASelected DmelDsecHybrids': return "Drosophila densovirus"
    if v == 'FHV like': return "FHV-like virus"
    if v == 'DmelBirnavirus like': return "Dmel birnavirus-like"
    if v == 'CellCulture Reovirus like': return "Cell culture reovirus-like"
    return v


def semantic_classify_bulk_sample(row, bs):
    study = row[1].strip()
    exp_title = row[11].strip() if len(row) > 11 else ''

    attrs = bs.get('attributes', {})
    title = bs.get('title', '')
    comments = ' '.join(bs.get('comments', []))

    def get_attr_val(keys):
        for k, v in attrs.items():
            for key in keys:
                if key in k.lower():
                    return v.lower().strip()
        return ''

    tissue = get_attr_val(['tissue', 'organ', 'body_site', 'organism_part'])
    cell_line = get_attr_val(['cell line', 'cell_line', 'cell_type', 'cell type', 'cell culture'])
    source_name = get_attr_val(['source_name', 'source name', 'sample_type', 'isolate'])
    dev_stage = get_attr_val(['developmental stage', 'dev_stage', 'stage', 'age'])
    tit_low = title.lower().strip()
    comm_low = comments.lower().strip()
    exp_low = exp_title.lower().strip()

    sample_text = f"{tissue} | {cell_line} | {source_name} | {dev_stage} | {tit_low} | {comm_low} | {exp_low}"

    # 1. Cell lines
    is_false_cl = any(x in cell_line for x in ['whole dissected ovar', 'dissected ovar', 'ovary', 'ovaries', 'testis', 'testes', 'all cells in brain', 'follicle cells', 'neuroblasts'])
    cl_patterns = r'\b(s2|s2r\+|s-2r\+|sl2|s2-np|s2-dr|s2-drsc|schneider|kc167|\bkc\b|oss|oscs?|fgs/oss|ovarian\s*somatic\s*(cells?|sheath)|bg3|bg1|bg2|ml-dmbg\w*|cl\.8|cme|cme\s*w1\s*cl\.8\+|clone\s*8|dl1|s3|mb06|d\.mel-2|dmel2|ml-dm\w+|1182-4h|gm2|sg4|cell[- ]?lines?|cell[- ]?cultures?|cultured\s*cells)\b'

    if re.search(cl_patterns, sample_text):
        if not is_false_cl and cell_line:
            return ('Cell Line', 'Cell line', 'In vitro cultured cell line')
        if re.search(r'\b(oss|oscs?|fgs/oss|ovarian\s*somatic\s*(cells?|sheath))\b', sample_text):
            return ('Cell Line', 'Cell line: OSC / OSS', 'In vitro ovarian cell line')
        if re.search(r'\b(s2|s2r\+|s-2r\+|sl2|s2-np|s2-dr|s2-drsc|schneider)\b', sample_text):
            return ('Cell Line', 'Cell line: S2', 'In vitro Schneider 2 cell line')
        if re.search(r'\b(kc167|\bkc\b)\b', sample_text):
            return ('Cell Line', 'Cell line: Kc167', 'In vitro Kc167 cell line')
        if re.search(r'\b(bg3|bg1|bg2|ml-dmbg\w*)\b', sample_text):
            return ('Cell Line', 'Cell line: ML-DmBG3', 'In vitro CNS cell line')
        if re.search(r'\b(cl\.8|cme|clone\s*8)\b', sample_text):
            return ('Cell Line', 'Cell line: Cl.8', 'In vitro wing disc cell line')
        if re.search(r'\b(dl1|s3|mb06|d\.mel-2|dmel2|ml-dm\w+|1182-4h|gm2|sg4)\b', sample_text):
            return ('Cell Line', 'Cell line: Other', 'In vitro cultured cell line')
        if 'cell' in tissue and ('line' in tissue or 'culture' in tissue):
            return ('Cell Line', 'Cell line: Other', 'In vitro cultured cell line')
        if 'cell line' in sample_text or 'cell culture' in sample_text or 'cultured cells' in sample_text:
            return ('Cell Line', 'Cell line: Other', 'In vitro cultured cell line')

    # 2. Carcass / body wall
    if any(k in sample_text for k in ['carcass', 'body wall', 'entire body except head', 'periphery (entire body except head)', 'bodies with testes and accessory glands removed']):
        return ('Dissected Tissue', 'Carcass (body wall)', 'Dissected body wall / carcass')

    # 3. Whole body subtractions
    if re.search(r'\bwhole\s+(body|fly|organism|animal|fles)\s+(without|minus|except|no|lacking)\b', sample_text) or \
       re.search(r'\b(without|minus|except|no)\s+(testis|testes|ovary|ovaries|head)\b', sample_text):
        return ('Whole Organism', 'Whole adult fly (subtraction)', 'Whole body preparation with organ subtracted')

    # 4. Whole organism
    if any(re.search(r'\b(whole\s*fly|whole\s*flies|whole\s*body|whole\s*adult|whole\s*animal|whole\s*organism|whole\s*tissue)\b', txt) for txt in [tissue, source_name, tit_low, exp_low]):
        return ('Whole Organism', 'Whole adult fly', 'Intact adult whole fly')
    if any(k in source_name for k in ['adult flies', 'adultfemale', 'adultmale', 'adult male', 'adult female', 'mated females', 'virgin females']) and not tissue:
        if not any(re.search(r'\b(head|brain|eye|ovary|testis|gut|fat body|tubule|salivary|discs?)\b', txt) for txt in [tit_low, exp_low, comm_low]):
            return ('Whole Organism', 'Whole adult fly', 'Adult whole flies')

    if any(re.search(r'\b(embryo|embryos|blastoderm|egg|eggs|unfertilized eggs|activated eggs|e0-4|e4-8|e8-12|e12-16|e16-20|e20-24)\b', txt) for txt in [tissue, source_name, dev_stage, tit_low, exp_low]) \
       and not any(re.search(r'\b(ovary|ovaries|oocyte|oocytes)\b', txt) for txt in [tissue, source_name, tit_low, comm_low]):
        return ('Whole Organism', 'Whole embryo', 'Embryo')

    if any(re.search(r'\b(larva|larvae|larval|instar|wandering larva|l1|l2|l3|dark gut stage|light blue gut stage|clear gut stage)\b', txt) for txt in [tissue, source_name, dev_stage, tit_low, exp_low]) \
       and not any(re.search(r'\b(brain|cns|discs?|gut|fat\s*body|salivary|tubule)\b', txt) for txt in [tissue, source_name, tit_low, comm_low, exp_low]):
        return ('Whole Organism', 'Whole larva', 'Whole larva')

    if any(re.search(r'\b(pupa|pupae|pupal|prepupa|prepupae|pharate|wpp)\b', txt) for txt in [tissue, source_name, dev_stage, tit_low, exp_low]) \
       and not any(re.search(r'\b(head|brain|eye|discs?|ovary|testis)\b', txt) for txt in [tissue, source_name, tit_low, comm_low, exp_low]):
        return ('Whole Organism', 'Whole pupa', 'Whole pupa')

    # 5. Dissected anatomical tissues
    if re.search(r'\b(head|heads|full heads|female heads|male heads|late pupae heads|decapitated head)\b', sample_text) and not re.search(r'\b(brain|eye-antennal|imaginal disc)\b', sample_text):
        return ('Dissected Tissue', 'Head', 'Dissected adult heads')

    if re.search(r'\b(brain|brains|central nervous system|central\s*nervous\s*system|cns|ventral nerve cord|optic lobe|mushroom body|mushroom bodies)\b', sample_text):
        return ('Dissected Tissue', 'Brain / CNS', 'Dissected brain / CNS')

    if re.search(r'\b(eye|eyes|retina|photoreceptor|ommatidi\w+|eye[- ]antennal|eye imaginal disc|eye\s*disc)\b', sample_text) and not re.search(r'\bwhite\b', sample_text):
        return ('Dissected Tissue', 'Eye', 'Dissected compound eye / eye-antennal disc')

    if re.search(r'\b(ovary|ovaries|oocyte|oocytes|germarium|egg chamber|follicle cell|follicle cells)\b', sample_text):
        return ('Dissected Tissue', 'Ovary / Oocyte', 'Dissected ovaries / oocytes')

    if re.search(r'\b(testis|testes|testicular|seminal vesicle)\b', sample_text):
        return ('Dissected Tissue', 'Testis', 'Dissected testes')

    if re.search(r'\b(accessory gland|accessory glands|accessoryglands|paragonia)\b', sample_text):
        return ('Dissected Tissue', 'Accessory gland', 'Dissected male accessory glands')

    if re.search(r'\b(gut|digestive tract|digestive system|midgut|hindgut|foregut|crop|proventriculus)\b', sample_text) and 'dark gut stage' not in sample_text:
        return ('Dissected Tissue', 'Digestive tract / Gut', 'Dissected digestive tract / gut')

    if re.search(r'\b(malpighian|tubule|tubules|renal tubule)\b', sample_text):
        return ('Dissected Tissue', 'Malpighian tubule', 'Dissected Malpighian tubules')

    if re.search(r'\b(fat body|fat bodies|fatbody|fatbodies|adult fat|larval fat|adipose)\b', sample_text):
        return ('Dissected Tissue', 'Fat body', 'Dissected fat body')

    if re.search(r'\bwing\s+(imaginal\s+)?disc\b', sample_text) and not re.search(r'\b(cl\.8|cme)\b', sample_text):
        return ('Dissected Tissue', 'Wing imaginal disc', 'Dissected wing imaginal disc')

    if re.search(r'\b(imaginal disc|imaginal discs|leg disc|genital disc|haltere disc)\b', sample_text):
        return ('Dissected Tissue', 'Imaginal discs (other)', 'Dissected imaginal discs')

    if re.search(r'\bsalivary\s*gland\b', sample_text):
        return ('Dissected Tissue', 'Salivary gland', 'Dissected salivary gland')

    if re.search(r'\b(heart|dorsal vessel)\b', sample_text):
        return ('Dissected Tissue', 'Heart / Dorsal vessel', 'Dissected heart / dorsal vessel')

    if study == 'PRJNA230057':
        return ('Dissected Tissue', 'Ovary / Oocyte', 'Curated ovary RNA-Seq')

    return ('Unspecified', 'Unspecified', 'Could not determine anatomical dissection with high confidence')


def semantic_classify_scrna_sample(row):
    assay = row.get('Assay Type', '').strip()
    organism = row.get('Organism', '').strip()

    if 'melanogaster' not in organism.lower():
        return ('Excluded', 'Non-melanogaster', f'Organism is {organism}')
    if 'rna-seq' not in assay.lower():
        return ('Excluded', f'Non-RNA-Seq ({assay})', f'Assay Type is {assay} (not RNA-Seq)')

    tissue = row.get('tissue', '').strip().lower()
    org_part = row.get('Organism_part', '').strip().lower()
    source_name = row.get('source_name', '').strip().lower()
    cell_type = row.get('cell_type', '').strip().lower()
    sampling_site = row.get('sampling_site', '').strip().lower()
    dev_stage = (row.get('Developmental_Stage', '') or row.get('dev_stage', '')).strip().lower()
    sample_name = row.get('Sample Name', '').strip().lower()
    lib_name = row.get('Library Name', '').strip().lower()

    sample_text = " | ".join([tissue, org_part, source_name, cell_type, sampling_site, dev_stage, sample_name, lib_name])

    if re.search(r'\b(s2|s2r\+|kc167|schneider|cell[- ]?line|spike-in)\b', sample_text):
        return ('Cell Line', 'Cell line / spike-in', 'In vitro cell line or spike-in control')

    if re.search(r'\b(midgut|hindgut|foregut|gut|intestine|intestinal\s*tract|digestive\s*tract|crop|proventriculus|enteroendocrine)\b', sample_text):
        return ('Dissected Tissue', 'Digestive tract / Gut', 'Dissected digestive tract / intestine / midgut')

    if re.search(r'\b(malpighian|tubule|tubules|ureter)\b', sample_text):
        return ('Dissected Tissue', 'Malpighian tubule', 'Dissected Malpighian tubules / ureter')

    if re.search(r'\b(eye[- ]antennal|eye\s*(imaginal\s*)?disc|\beye\b|\beyes\b|retina|photoreceptor|lamina\s*neurons?)\b', sample_text):
        return ('Dissected Tissue', 'Eye', 'Dissected eye / eye-antennal imaginal disc')

    if re.search(r'\bwing\s+(imaginal\s+)?disc\b', sample_text):
        return ('Dissected Tissue', 'Wing imaginal disc', 'Dissected wing imaginal disc')

    if re.search(r'\b(brain|brains|central\s*nervous\s*system|cns|vnc|ventral\s*nerve\s*cord|glia|glial|medulla\s*neuroblasts?|lplc\d+|lc4|optic\s*lobe|mushroom\s*bod(y|ies))\b', sample_text):
        return ('Dissected Tissue', 'Brain / CNS', 'Dissected brain / VNC / CNS neurons or glia')

    if re.search(r'\b(ovary|ovaries|oocyte|oocytes|germarium|egg\s*chamber|follicle\s*cells?|escort\s*cell)\b', sample_text):
        return ('Dissected Tissue', 'Ovary / Oocyte', 'Dissected ovary / ovarian cells')

    if re.search(r'\b(testis|testes|testicular)\b', sample_text):
        return ('Dissected Tissue', 'Testis', 'Dissected testis')

    if re.search(r'\b(head|heads)\b', sample_text):
        return ('Dissected Tissue', 'Head', 'Dissected head')

    if re.search(r'\b(hemocytes?|haemocytes?)\b', sample_text):
        return ('Dissected Tissue', 'Hemocytes', 'Isolated circulating hemocytes')

    if re.search(r'\b(whole\s*embryo|embryo|embryos)\b', " | ".join([tissue, org_part, source_name, dev_stage])):
        return ('Whole Organism', 'Whole embryo', 'Whole embryo')

    if re.search(r'\b(whole\s*fly|whole\s*flies|whole\s*body|whole\s*adult|whole\s*organism)\b', sample_text):
        return ('Whole Organism', 'Whole adult fly', 'Whole adult fly')

    return ('Unspecified', 'Unspecified', 'Could not determine anatomical dissection with high confidence')


def main():
    print(f"Building integrated Bulk RNA-seq + scRNA-seq dataset (threshold: >= {RPM_THRESHOLD:.0f} RPM, >= {MIN_READS_SAFEGUARD} reads)...")
    with open(CACHE_FILE, 'r', encoding='utf-8') as f:
        cache = json.load(f)

    bulk_bp_tissue = defaultdict(set)
    bulk_runs_tissue = defaultdict(set)
    bulk_virus_tissue_bp = defaultdict(lambda: defaultdict(set))
    bulk_virus_tissue_runs = defaultdict(lambda: defaultdict(set))
    bulk_virus_tissue_max_rpm = defaultdict(lambda: defaultdict(float))
    bulk_virus_tissue_max_reads = defaultdict(lambda: defaultdict(int))

    scrna_bp_tissue = defaultdict(set)
    scrna_runs_tissue = defaultdict(set)
    scrna_virus_tissue_bp = defaultdict(lambda: defaultdict(set))
    scrna_virus_tissue_runs = defaultdict(lambda: defaultdict(set))
    scrna_virus_tissue_max_rpm = defaultdict(lambda: defaultdict(float))
    scrna_virus_tissue_max_reads = defaultdict(lambda: defaultdict(int))

    long_rows = []

    # 1. Bulk RNA-seq (S5_Data.tsv)
    with open(S5_DATA, 'r', encoding='utf-8', errors='replace') as f:
        reader = csv.reader(f, delimiter='\t')
        header = next(reader)
        viral_col_indices = list(range(14, len(header)))

        for row in reader:
            if not row:
                continue
            if 'melanogaster' not in row[4].lower() or 'rna-seq' not in row[7].lower():
                continue

            run = row[0].strip()
            study = row[1].strip()
            sample = row[2].strip()
            bs = cache.get(sample, {})
            cat, assigned_label, _ = semantic_classify_bulk_sample(row, bs)
            if cat != 'Dissected Tissue':
                continue

            try:
                total_reads = float(row[10].replace(',', '').strip())
            except ValueError:
                total_reads = 0.0
            if total_reads <= 0:
                continue

            bulk_bp_tissue[assigned_label].add(study)
            bulk_runs_tissue[assigned_label].add(run)

            virus_reads = defaultdict(int)
            for col_idx in viral_col_indices:
                base_v = get_base_virus(header[col_idx])
                raw_val = row[col_idx].replace(',', '').strip() if col_idx < len(row) else '0'
                try:
                    cnt = int(float(raw_val))
                except ValueError:
                    cnt = 0
                if cnt > 0:
                    virus_reads[base_v] += cnt

            for base_v, cnt in virus_reads.items():
                rpm = (cnt / total_reads) * 1e6
                if rpm >= RPM_THRESHOLD and cnt >= MIN_READS_SAFEGUARD:
                    bulk_virus_tissue_bp[base_v][assigned_label].add(study)
                    bulk_virus_tissue_runs[base_v][assigned_label].add(run)
                    if rpm > bulk_virus_tissue_max_rpm[base_v][assigned_label]:
                        bulk_virus_tissue_max_rpm[base_v][assigned_label] = rpm
                    if cnt > bulk_virus_tissue_max_reads[base_v][assigned_label]:
                        bulk_virus_tissue_max_reads[base_v][assigned_label] = cnt
                    long_rows.append([
                        "Bulk_RNA_Seq", study, run, sample, assigned_label,
                        base_v, cnt, int(round(total_reads)), f"{rpm:.2f}", ""
                    ])

    # 2. scRNA-seq (scRNA.csv + all_samples_coverage.tsv)
    cov_by_run = defaultdict(dict)
    with open(SCRNA_COV, 'r', encoding='utf-8') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            cov_by_run[r['Sample_SRR'].strip()][r['#rname'].strip()] = {
                'numreads': int(r['numreads']),
                'coverage': float(r['coverage']),
            }

    with open(SCRNA_META, 'r', encoding='utf-8', errors='replace') as f:
        for row in csv.DictReader(f):
            run = row['Run'].strip()
            study = row['BioProject'].strip()
            sample = row['BioSample'].strip()

            cat, assigned_label, _ = semantic_classify_scrna_sample(row)
            if cat != 'Dissected Tissue':
                continue

            try:
                bases = float(row.get('Bases', 0) or 0)
                avg_len = float(row.get('AvgSpotLen', 0) or 0)
                total_spots = bases / avg_len if avg_len > 0 else 0.0
            except ValueError:
                total_spots = 0.0
            if total_spots <= 0:
                continue

            scrna_bp_tissue[assigned_label].add(study)
            scrna_runs_tissue[assigned_label].add(run)

            run_cov = cov_by_run.get(run, {})
            for raw_v, base_v in SCRNA_VIRUS_MAP.items():
                v_info = run_cov.get(raw_v, {'numreads': 0, 'coverage': 0.0})
                cnt = v_info['numreads']
                rpm = (cnt / total_spots) * 1e6
                if rpm >= RPM_THRESHOLD and cnt >= MIN_READS_SAFEGUARD:
                    scrna_virus_tissue_bp[base_v][assigned_label].add(study)
                    scrna_virus_tissue_runs[base_v][assigned_label].add(run)
                    if rpm > scrna_virus_tissue_max_rpm[base_v][assigned_label]:
                        scrna_virus_tissue_max_rpm[base_v][assigned_label] = rpm
                    if cnt > scrna_virus_tissue_max_reads[base_v][assigned_label]:
                        scrna_virus_tissue_max_reads[base_v][assigned_label] = cnt
                    long_rows.append([
                        "scRNA_Seq", study, run, sample, assigned_label,
                        base_v, cnt, int(round(total_spots)), f"{rpm:.2f}", f"{v_info['coverage']:.2f}"
                    ])

    all_detected_viruses = sorted(set(bulk_virus_tissue_bp.keys()) | set(scrna_virus_tissue_bp.keys()))
    tissues_with_detections = sorted(
        set(t for v in bulk_virus_tissue_bp for t in bulk_virus_tissue_bp[v]) |
        set(t for v in scrna_virus_tissue_bp for t in scrna_virus_tissue_bp[v])
    )
    all_examined_tissues = sorted(set(bulk_bp_tissue.keys()) | set(scrna_bp_tissue.keys()))

    with open(TISSUE_TOTALS_TSV, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow([
            "Tissue", "Has_Detection_100RPM",
            "Bulk_Total_BioProjects_Examined", "scRNA_Total_BioProjects_Examined", "Total_BioProjects_Examined",
            "Bulk_Total_Runs_Examined", "scRNA_Total_Runs_Examined", "Total_Runs_Examined"
        ])
        for t in all_examined_tissues:
            b_bps = bulk_bp_tissue.get(t, set())
            s_bps = scrna_bp_tissue.get(t, set())
            b_runs = bulk_runs_tissue.get(t, set())
            s_runs = scrna_runs_tissue.get(t, set())
            writer.writerow([
                t, "Yes" if t in tissues_with_detections else "No",
                len(b_bps), len(s_bps), len(b_bps | s_bps),
                len(b_runs), len(s_runs), len(b_runs | s_runs)
            ])

    with open(SUMMARY_TSV, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow([
            "Virus", "Tissue", "Assayed_in_scRNA",
            "Bulk_Supported_BioProjects", "scRNA_Supported_BioProjects", "Supported_BioProjects",
            "Bulk_Supported_Runs", "scRNA_Supported_Runs", "Supported_Runs",
            "Max_RPM", "Max_Read_Count",
            "Bulk_Total_BioProjects_Examined", "scRNA_Total_BioProjects_Examined", "Total_BioProjects_Examined"
        ])
        for v in all_detected_viruses:
            assayed_sc = "Yes" if v in SCRNA_ASSAYED_VIRUSES else "No"
            for t in tissues_with_detections:
                b_v_bp = bulk_virus_tissue_bp[v].get(t, set())
                s_v_bp = scrna_virus_tissue_bp[v].get(t, set())
                comb_bp = b_v_bp | s_v_bp
                if len(comb_bp) == 0:
                    continue
                b_v_runs = bulk_virus_tissue_runs[v].get(t, set())
                s_v_runs = scrna_virus_tissue_runs[v].get(t, set())
                comb_runs = b_v_runs | s_v_runs
                max_rpm = max(bulk_virus_tissue_max_rpm[v].get(t, 0.0), scrna_virus_tissue_max_rpm[v].get(t, 0.0))
                max_reads = max(bulk_virus_tissue_max_reads[v].get(t, 0), scrna_virus_tissue_max_reads[v].get(t, 0))
                b_tot_bp = bulk_bp_tissue.get(t, set())
                s_tot_bp = scrna_bp_tissue.get(t, set())
                writer.writerow([
                    v, t, assayed_sc,
                    len(b_v_bp), len(s_v_bp), len(comb_bp),
                    len(b_v_runs), len(s_v_runs), len(comb_runs),
                    f"{max_rpm:.2f}", max_reads,
                    len(b_tot_bp), len(s_tot_bp), len(b_tot_bp | s_tot_bp)
                ])

    with open(LONG_TSV, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow([
            "Dataset", "BioProject", "Run_Accession", "BioSample", "Tissue",
            "Virus", "Viral_Reads", "Total_Reads_or_Spots", "RPM", "Coverage_Pct"
        ])
        writer.writerows(long_rows)

    print(f"Detected {len(all_detected_viruses)} viruses across {len(tissues_with_detections)} positive tissues ({len(long_rows)} positive runs).")
    print("Wrote:")
    print(" -", SUMMARY_TSV)
    print(" -", TISSUE_TOTALS_TSV)
    print(" -", LONG_TSV)


if __name__ == '__main__':
    main()
