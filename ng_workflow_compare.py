#!/usr/bin/env python3
import argparse, json, zipfile, re, sys
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Set
import pandas as pd

VERBOSE = False
def log(*a):
    if VERBOSE:
        print("[ng-compare]", *a, file=sys.stderr)

# ==================== Loaders ====================
def load_485(path: Path):
    try:
        import tomllib
    except Exception:
        import tomli as tomllib
    cfg = tomllib.load(open(path, "rb"))
    antimicrobials = [str(x).upper() for x in cfg.get("antimicrobials", [])]
    mechanisms = cfg.get("mechanisms", [])
    by_drug: Dict[str, List[dict]] = {}
    for mech in mechanisms:
        phenos = mech.get("phenotypes", [])
        members = mech.get("members", [])
        for p in phenos:
            effect = str(p.get("effect","")).upper()
            for drug in [str(x).upper() for x in p.get("profile", [])]:
                by_drug.setdefault(drug, []).append({"effect": effect, "members": members})
    return antimicrobials, by_drug

def load_aliases(path: Optional[Path]) -> Dict[str, Tuple[str, Optional[str]]]:
    if not path or not Path(path).exists(): return {}
    try:
        import tomllib
    except Exception:
        import tomli as tomllib
    data = tomllib.load(open(path, "rb"))
    ali = {}
    for key in ("aliases","alias","element_aliases"):
        if key in data and isinstance(data[key], dict):
            for k,v in data[key].items():
                if isinstance(v, dict) and "gene" in v:
                    ali[str(k).lower()] = (str(v["gene"]), str(v.get("variant")) if v.get("variant") is not None else None)
                elif isinstance(v, list) and len(v)>=1:
                    g = str(v[0]); var = (str(v[1]) if len(v)>1 else None)
                    ali[str(k).lower()] = (g, var)
    return ali

# ==================== Utilities ====================
def norm_sid(x: str) -> str:
    s = str(x or "").strip()
    s = re.sub(r"(?i)_filtered.*$", "", s)
    s = re.sub(r"[^A-Za-z0-9]+", "", s)
    return s.lower()

def read_table(path: Path) -> pd.DataFrame:
    if not path or not Path(path).exists(): return pd.DataFrame()
    # Try TSV then CSV
    for sep in ("\t", ","):
        try:
            return pd.read_csv(path, sep=sep, dtype=str)
        except Exception:
            continue
    return pd.DataFrame()

DOCKER_RE = re.compile(r'(?:docker|container|image|registry|sha256|digest|ghcr\.io|gcr\.io|docker\.io|quay\.io)', re.IGNORECASE)
GS_PREFIX = re.compile(r'^\s*gs://', re.IGNORECASE)

# ---- Hard-exclude columns (exact names from user) ----
EXCLUDE_COLS = {
"abricate_abaum_database","abricate_abaum_docker","abricate_abaum_plasmid_tsv","abricate_abaum_plasmid_type_genes","abricate_abaum_version",
"abricate_database","abricate_docker","abricate_genes","abricate_results_tsv","abricate_version","abricate_vibrio_biotype","abricate_vibrio_ctxA",
"abricate_vibrio_database","abricate_vibrio_detailed_tsv","abricate_vibrio_docker","abricate_vibrio_ompW","abricate_vibrio_serogroup",
"abricate_vibrio_toxR","abricate_vibrio_version","agrvate_agr_canonical","agrvate_agr_group","agrvate_agr_match_score","agrvate_agr_multiple",
"agrvate_agr_num_frameshifts","agrvate_docker","agrvate_results","agrvate_summary","agrvate_version",
"amrfinderplus_amr_betalactam_betalactam_genes","amrfinderplus_amr_betalactam_carbapenem_genes","amrfinderplus_amr_betalactam_cephalosporin_genes",
"amrfinderplus_amr_betalactam_cephalothin_genes","amrfinderplus_amr_betalactam_genes","amrfinderplus_amr_betalactam_methicillin_genes",
"arln_assembly_ratio","arln_assembly_zscore","arln_r1_q30_clean","arln_r1_q30_raw","arln_r2_q30_clean","arln_r2_q30_raw","arln_stats_docker_version",
"arln_taxon_assembly_ratio_stdev","arln_taxon_gc_mean","arln_taxon_gc_percent_stdev","bakta_gbff","bakta_gff3","bakta_plot","bakta_summary",
"bakta_tsv","bakta_version","clockwork_decontaminated_read1","clockwork_decontaminated_read2","contigs_gfa","ectyper_predicted_serotype","ectyper_results",
"ectyper_version","emmtyper_docker","emmtyper_emm_type","emmtyper_results_tsv","emmtyper_version","emmtypingtool_docker","emmtypingtool_emm_type",
"emmtypingtool_results_xml","emmtypingtool_version","fastp_html_report","fastp_version","fastqc_clean1_html","fastqc_clean2_html","fastqc_docker",
"fastqc_num_reads_clean1","fastqc_num_reads_clean2","fastqc_num_reads_clean_pairs","fastqc_num_reads_raw1","fastqc_num_reads_raw2",
"fastqc_num_reads_raw_pairs","fastqc_raw1_html","fastqc_raw2_html","fastqc_version","gamma_docker","gamma_fasta","gamma_gff","gamma_results","gamma_version",
"genotyphi_final_genotype","genotyphi_genotype_confidence","genotyphi_mykrobe_json","genotyphi_report_tsv","genotyphi_species","genotyphi_st_probes_percent_coverage",
"genotyphi_version","hicap_docker","hicap_genes","hicap_results_tsv","hicap_serotype","hicap_version","kaptive_k_locus","kaptive_k_type",
"kaptive_kl_confidence","kaptive_oc_locus","kaptive_ocl_confidence","kaptive_output_file_k","kaptive_output_file_oc","kaptive_version","kleborate_docker",
"kleborate_genomic_resistance_mutations","kleborate_key_resistance_genes","kleborate_klocus","kleborate_klocus_confidence","kleborate_ktype",
"kleborate_mlst_sequence_type","kleborate_olocus","kleborate_olocus_confidence","kleborate_otype","kleborate_output_file","kleborate_resistance_score",
"kleborate_version","kleborate_virulence_score","kmerfinder_database","kmerfinder_docker","kmerfinder_query_coverage","kmerfinder_results_tsv",
"kmerfinder_template_coverage","kmerfinder_top_hit","kraken2_database","kraken2_report","kraken2_version","kraken_docker","legsta_predicted_sbt","legsta_results",
"legsta_version","lissero_results","lissero_serotype","lissero_version","meningotype_BAST","meningotype_FetA","meningotype_NHBA","meningotype_NadA",
"meningotype_PorA","meningotype_PorB","meningotype_fHbp","meningotype_serogroup","meningotype_tsv","meningotype_version","midas_docker","midas_primary_genus",
"midas_report","midas_secondary_genus","midas_secondary_genus_abundance","midas_secondary_genus_coverage","pasty_all_serogroups","pasty_blast_hits","pasty_comment",
"pasty_docker","pasty_serogroup","pasty_serogroup_coverage","pasty_serogroup_fragments","pasty_summary_tsv","pasty_version","pbptyper_docker",
"pbptyper_pbptype_predicted_tsv","pbptyper_predicted_1A_2B_2X","pbptyper_version","poppunk_GPS_db_version","poppunk_docker","poppunk_gps_cluster",
"poppunk_gps_external_cluster_csv","poppunk_version","qc_check","qc_standard","read1_concatenated","read2_concatenated","resfinder_pheno_table_species",
"resfinder_pointfinder_pheno_table","resfinder_pointfinder_results","seqsero2_note","seqsero2_predicted_antigenic_profile","seqsero2_predicted_contamination",
"seqsero2_predicted_serotype","seqsero2_report","seqsero2_version","seroba_ariba_identity","seroba_ariba_serotype","seroba_details","seroba_docker",
"seroba_serotype","seroba_version","serotypefinder_docker","serotypefinder_report","serotypefinder_serotype","shigatyper_docker","shigatyper_hits_tsv",
"shigatyper_ipaB_presence_absence","shigatyper_notes","shigatyper_predicted_serotype","shigatyper_summary_tsv","shigatyper_version","shigeifinder_H_antigen",
"shigeifinder_H_antigen_reads","shigeifinder_O_antigen","shigeifinder_O_antigen_reads","shigeifinder_cluster","shigeifinder_cluster_reads","shigeifinder_docker",
"shigeifinder_docker_reads","shigeifinder_ipaH_presence_absence","shigeifinder_ipaH_presence_absence_reads","shigeifinder_notes","shigeifinder_notes_reads",
"shigeifinder_num_virulence_plasmid_genes","shigeifinder_num_virulence_plasmid_genes_reads","shigeifinder_report","shigeifinder_report_reads",
"shigeifinder_serotype","shigeifinder_serotype_reads","shigeifinder_version","shigeifinder_version_reads","sistr_allele_fasta","sistr_allele_json",
"sistr_antigenic_formula","sistr_cgmlst","sistr_h1_antigens","sistr_h2_antigens","sistr_o_antigens","sistr_predicted_serotype","sistr_results","sistr_serogroup",
"sistr_serotype_cgmlst","sistr_version","sonneityping_final_genotype","sonneityping_final_report_tsv","sonneityping_genotype_confidence","sonneityping_genotype_name",
"sonneityping_mykrobe_docker","sonneityping_mykrobe_report_csv","sonneityping_mykrobe_report_json","sonneityping_mykrobe_version","sonneityping_species",
"spatyper_docker","spatyper_repeats","spatyper_tsv","spatyper_type","spatyper_version","srst2_vibrio_biotype","srst2_vibrio_ctxA","srst2_vibrio_database",
"srst2_vibrio_detailed_tsv","srst2_vibrio_docker","srst2_vibrio_ompW","srst2_vibrio_serogroup","srst2_vibrio_toxR","srst2_vibrio_version","staphopiasccmec_docker",
"staphopiasccmec_hamming_distance_tsv","staphopiasccmec_results_tsv","staphopiasccmec_types_and_mecA_presence","staphopiasccmec_version","stxtyper_all_hits",
"stxtyper_ambiguous_hits","stxtyper_complete_operons","stxtyper_docker","stxtyper_extended_operons","stxtyper_novel_hits","stxtyper_num_hits","stxtyper_partial_hits",
"stxtyper_report","stxtyper_stx_frameshifts_or_internal_stop_hits","stxtyper_version","taxon_table_status","tbp_parser_average_genome_depth",
"tbp_parser_coverage_report","tbp_parser_docker","tbp_parser_genome_percent_coverage","tbp_parser_laboratorian_report_csv","tbp_parser_lims_report_csv",
"tbp_parser_looker_report_csv","tbp_parser_version","tbprofiler_dr_type","tbprofiler_main_lineage","tbprofiler_median_depth","tbprofiler_output_bai",
"tbprofiler_output_bam","tbprofiler_output_file","tbprofiler_output_vcf","tbprofiler_pct_reads_mapped","tbprofiler_resistance_genes","tbprofiler_sub_lineage",
"tbprofiler_version","ts_mlst_novel_alleles","ts_mlst_secondary_novel_alleles","vibecheck_classification_notes","vibecheck_confidence","vibecheck_docker",
"vibecheck_lineage_report","vibecheck_top_lineage","vibecheck_version","virulencefinder_docker","virulencefinder_hits","virulencefinder_report_tsv"
}
EXCLUDE_COLS_LOWER = {c.lower() for c in EXCLUDE_COLS}

def apply_exclude_list(df: pd.DataFrame, label: str) -> pd.DataFrame:
    if df is None or df.empty: 
        return df
    drop = [c for c in df.columns if str(c).lower() in EXCLUDE_COLS_LOWER]
    if drop and VERBOSE:
        log(f"{label}: dropping {len(drop)} hard-excluded columns")
    return df.drop(columns=drop, errors="ignore")

def drop_empty_like_columns(df: pd.DataFrame, label: str) -> pd.DataFrame:
    """Drop columns that are entirely empty/NA/blank or dominated by gs:// or docker-like values."""
    if df is None or df.empty: return df
    drop = []
    for c in df.columns:
        s = df[c].astype(str).fillna("").str.strip()
        nonempty = s[s != ""]
        if nonempty.empty:
            drop.append(c); continue
        if (nonempty.str.match(GS_PREFIX).mean() >= 0.75):
            drop.append(c); continue
        if DOCKER_RE.search(str(c)) or nonempty.apply(lambda x: bool(DOCKER_RE.search(x))).mean() >= 0.80:
            drop.append(c); continue
    if drop and VERBOSE:
        log(f"{label}: dropping {len(drop)} all-empty/gs/docker-like columns")
    return df.drop(columns=drop, errors="ignore")

def ensure_sample_id(df: pd.DataFrame, label: str) -> pd.DataFrame:
    """Ensure 'sample_id' + 'sample_key' exist.
    - Accept Terra headers like 'entity:..._id' (any case, trims BOM/whitespace)
    - Otherwise, pick the column with the most non-empty values
    """
    if df is None or df.empty:
        return pd.DataFrame(columns=["sample_id", "sample_key"])

    # Clean headers
    clean_map = {}
    for c in df.columns:
        name = str(c).replace("\ufeff", "").strip()
        clean_map[c] = name
    if clean_map:
        df = df.rename(columns=clean_map)

    # Drop obviously empty/noisy columns early to stabilize ID pick
    df = drop_empty_like_columns(df, f"{label}-pre")

    cols = list(df.columns)
    if not cols:
        return pd.DataFrame(columns=["sample_id","sample_key"])

    sid_col = None
    # 1) Direct 'sample_id'
    for c in cols:
        if str(c).strip().lower() == "sample_id":
            sid_col = c; break
    # 2) Terra 'entity:*_id'
    if sid_col is None:
        ent_re = re.compile(r'^\s*entity:[^\s]+_id\s*$', re.IGNORECASE)
        ent_cols = [c for c in cols if ent_re.match(str(c).strip())]
        if ent_cols:
            sid_col = ent_cols[0]
    # 3) Most non-empty values
    if sid_col is None:
        counts = {c: int((df[c].astype(str).fillna("").str.strip() != "").sum()) for c in cols}
        sid_col = max(counts, key=counts.get)

    if VERBOSE:
        log(f"{label}: using ID column → {sid_col!r}")

    if sid_col != "sample_id":
        df = df.rename(columns={sid_col: "sample_id"})

    # Normalize and attach sample_key
    df["sample_id"] = df["sample_id"].astype(str)
    df["sample_key"] = df["sample_id"].map(norm_sid)

    return df

def build_manifest(fq: pd.DataFrame, tp_raw: pd.DataFrame, nf: pd.DataFrame) -> pd.DataFrame:
    """Prefer FASTQ, else union of TP and NF. Always returns sample_id/sample_key."""
    frames = []
    for label, df in (("FASTQ", fq), ("TP", tp_raw), ("NF", nf)):
        df2 = ensure_sample_id(df, label)
        if df2 is not None and not df2.empty:
            frames.append(df2[["sample_id","sample_key"]])
    if not frames:
        return pd.DataFrame(columns=["sample_id","sample_key"])
    man = pd.concat(frames, ignore_index=True).drop_duplicates(subset=["sample_key"]).reset_index(drop=True)
    return man

# ==================== PW jsn parsing ====================
def parse_pw_jsn(zip_path: Path) -> Dict[str, dict]:
    """Parse AMRsearch/Pathogenwatch JSONs.
    Returns:
      {
        sample_key: {
          "tokens": List[str],
          "profile": {
            DRUG: {
              "state": str,
              "determinants": List[(gene, variant, effect)],
              "rules": List[str]  # e.g., ["gyrA_S91F=RESISTANT", "parC_S87N=INTERMEDIATE"]
            }
          }
        }
      }
    """
    out: Dict[str, dict] = {}
    if not zip_path or not Path(zip_path).exists():
        return out
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = [n for n in zf.namelist() if n.lower().endswith((".jsn",".json"))]
        for name in names:
            try:
                data = json.loads(zf.read(name).decode("utf-8", errors="ignore"))
            except Exception:
                continue
            sid = data.get("assemblyId") or data.get("sampleId") or data.get("sample") or ""
            sk = norm_sid(sid)
            toks: List[str] = []

            # flat tokens from top-level fields
            for k in ("acquired","variants"):
                for v in (data.get(k) or []):
                    toks.append(str(v))

            for m in (data.get("matches") or []):
                for rv in (m.get("resistanceVariants") or []):
                    # rv may be a dict or bare string
                    if isinstance(rv, dict):
                        g = str(rv.get("gene") or rv.get("refId") or "").strip()
                        vv = str(rv.get("variant") or rv.get("name") or "").strip()
                        if g and vv:
                            toks.append(f"{g}_{vv}")
                        elif g:
                            toks.append(g)
                        elif vv:
                            toks.append(vv)
                    else:
                        toks.append(str(rv))

            prof: Dict[str, dict] = {}
            for item in (data.get("resistanceProfile") or []):
                agent = (item.get("agent") or {})
                key = str(agent.get("key") or "").upper()
                state = str(item.get("state") or "").upper()
                dets: List[Tuple[str, Optional[str], Optional[str]]] = []
                det = (item.get("determinants") or {})
                for acq in (det.get("acquired") or []):
                    if isinstance(acq, dict):
                        g = str(acq.get("gene") or "").strip()
                        eff = str(acq.get("resistanceEffect") or "").upper() or None
                        if g:
                            dets.append((g, None, eff)); toks.append(g)
                    else:
                        g = str(acq).strip()
                        if g:
                            dets.append((g, None, None)); toks.append(g)
                for var in (det.get("variants") or []):
                    if isinstance(var, dict):
                        g = str(var.get("gene") or "").strip()
                        vv = str(var.get("variant") or "").strip()
                        eff = str(var.get("resistanceEffect") or "").upper() or None
                        if g and vv:
                            dets.append((g, vv, eff)); toks.append(f"{g}_{vv}")
                        elif g:
                            dets.append((g, None, eff)); toks.append(g)
                    else:
                        s = str(var).strip()
                        toks.append(s)

                # determinantRules: map of rule_name -> effect
                rules_map = item.get("determinantRules") or {}
                rules_list = []
                if isinstance(rules_map, dict):
                    for rk, rv in rules_map.items():
                        eff = str(rv).upper()
                        rules_list.append(f"{rk}={eff}")
                elif isinstance(rules_map, list):
                    for r in rules_map:
                        if isinstance(r, dict):
                            n = str(r.get("name") or r.get("rule") or "")
                            eff = str(r.get("effect") or "").upper()
                            if n:
                                rules_list.append(f"{n}={eff}" if eff else n)
                        else:
                            rules_list.append(str(r))

                if key:
                    prof[key] = {"state": state, "determinants": dets, "rules": rules_list}
            out[sk] = {"tokens": toks, "profile": prof}
    return out

# ==================== Token -> canonical elements ====================
def canon_from_token(tok: str) -> Optional[Tuple[str, Optional[str]]]:
    t = (tok or "").strip()
    tl = t.lower()
    # 23S rRNA
    m = re.search(r'\b23s\b.*?([acgt])(\d{3,4})([acgt])', tl)
    if m: return ("23S_rDNA", f"{m.group(1)}{m.group(2)}{m.group(3)}")
    # gyrA/parC/rpsJ substitutions
    m = re.search(r'\b(gyra|parc|rpsj|rps[e])\b.*?([a-z])(\d{2,3})([a-z])', tl)
    if m:
        gene_map = {"gyra":"gyrA","parc":"parC","rpsj":"rpsJ","rpse":"rpsE"}
        return (gene_map[m.group(1)], f"{m.group(2)}{m.group(3)}{m.group(4)}")
    # penA A501 variants or named alleles
    m = re.search(r'\bpena\b.*?(a501[vtp])', tl)
    if m: return ("penA", m.group(1))
    m = re.search(r'\bpena\b.*?(\d+\.\d+)', tl)
    if m: return ("penA", m.group(1))
    # ponA1 L421P
    m = re.search(r'\bpona1?\b.*?(l421p)', tl)
    if m: return ("ponA1", "l421p")
    # porB 120/121
    m = re.search(r'\bporb(?:1b)?\b.*?([ga])(\d{3})([a-z])', tl)
    if m: return ("porB1b", f"{m.group(1)}{m.group(2)}{m.group(3)}")
    # mtrR promoter -57del
    if "mtrr" in tl and "-57del" in tl:
        return ("mtrR_promoter", "a-57del")
    # gene-only acquisitions / promoters / mosaics
    for g in ["blatem","tetm","erma","ermb","ermc","ermf","mefa","folp","rpob","rpld","rplv",
              "norpromoter","norm_promoter","macab_promoter","mtrd_mosaic","mtrr_mosaic"]:
        if g in tl:
            gmap = {
                "blatem":"blaTEM","tetm":"tetM","erma":"ermA","ermb":"ermB","ermc":"ermC","ermf":"ermF",
                "mefa":"mefA","folp":"folP","rpob":"rpoB","rpld":"rplD","rplv":"rplV",
                "norpromoter":"norM_promoter","norm_promoter":"norM_promoter",
                "macab_promoter":"macAB_promoter","mtrd_mosaic":"mtrD_mosaic",
                "mtrr_mosaic":"mtrR_promoter_mosaic_1"
            }
            return (gmap.get(g, g), None)
    return None

def elements_from_tokens(tokens: List[str], aliases: Dict[str, Tuple[str, Optional[str]]]) -> Set[Tuple[str, Optional[str]]]:
    els: Set[Tuple[str, Optional[str]]] = set()
    for raw in tokens or []:
        s = str(raw).strip()
        if not s: continue
        key = s.lower()
        if key in aliases:
            els.add(aliases[key]); continue
        got = canon_from_token(s)
        if got: els.add(got)
    return els

# ==================== NF -> tokens from columns ====================
WT = {"gyrA":{91:"S",95:"D"}, "parC":{87:"S",91:"E"}, "rpsJ":{57:"V"}, "23S":{2058:"A",2059:"A",2611:"C"}, "ponA1":{421:"L"}, "penA":{501:"A"}}

def nf_row_to_tokens(row: pd.Series) -> List[str]:
    t: List[str] = []
    def add(s): s and t.append(s)
    # 23S
    for pos in (2058,2059,2611):
        base = (row.get(f"23S-{pos} base") or "").strip().upper()
        if base and base != "skip":
            ref = WT["23S"].get(pos)
            if ref and base != ref: add(f"23S rRNA {ref}{pos}{base}")
    # gyrA / parC / rpsJ
    for gene, spec in (("gyrA", WT["gyrA"]),("parC", WT["parC"])):
        for pos, ref in spec.items():
            aa = (row.get(f"{gene} aa{pos}") or "").strip().upper()
            if aa and aa != "skip" and aa != ref: add(f"{gene} {ref}{pos}{aa}")
    aa = (row.get("rpsJ aa57") or "").strip().upper()
    if aa and aa not in ("", "skip") and aa != "V": add(f"rpsJ V57{aa}")
    # penA
    aa501 = (row.get("penA aa501") or "").strip().upper()
    if aa501 and aa501 not in ("", "skip") and aa501 != "A": add(f"penA A501{aa501}")
    if (row.get("penA D345ins") or "").strip().lower() == "true": add("penA D345ins")
    # ponA1
    aa421 = (row.get("ponA aa421") or "").strip().upper()
    if aa421 and aa421 not in ("", "skip") and aa421 != "L" and aa421 == "P": add("ponA1 L421P")
    # porB string
    porb = (row.get("porB") or "").strip()
    for m in re.finditer(r'\b([GA])(\d{3})([A-Z])\b', porb): add(f"porB {m.group(1)}{m.group(2)}{m.group(3)}")
    # mtrR promoter 5-mer (if present and not all A's, treat as variant token)
    prom = (row.get("mtrR promoter") or "").strip().upper()
    if prom and prom not in ("A"*len(prom), "NF"): add("mtrR_promoter variant")
    # mtrR premature stop flag
    if (row.get("mtrR premature stop") or "").strip().lower() == "true": add("mtrR premature stop")
    return [s.lower() for s in t]

# ==================== Mechanisms ====================
def mechanism_members(mech: dict) -> List[Tuple[str, Optional[str], bool]]:
    out = []
    for m in mech.get("members", []):
        if isinstance(m, str):
            out.append((m, None, False))
        elif isinstance(m, dict):
            g = m.get("gene") or m.get("name")
            vars_ = m.get("variants", [])
            if vars_: 
                for v in vars_: out.append((str(g), str(v).lower(), True))
            else:
                out.append((str(g), None, False))
    return out

def evaluate_drug(els: Set[Tuple[str, Optional[str]]], drug: str, by_drug: Dict[str, List[dict]]):
    mechs = by_drug.get(drug, [])
    present_gene = set(g for g,_ in els)
    present_var = set((g,(v or "").lower()) for g,v in els if v)
    relevant_genes = set()
    for mech in mechs:
        for g,v,_ in mechanism_members(mech): relevant_genes.add(g)
    present_relevant = sorted(g for g in present_gene if g in relevant_genes)

    # check R mechanisms
    for mech in mechs:
        if "RESIST" not in (mech.get("effect","").upper()): continue
        members = mechanism_members(mech)
        ok = True
        for g,v,req_var in members:
            if req_var:
                if (g,(v or "")) not in present_var: ok = False; break
            else:
                if g not in present_gene: ok = False; break
        if ok:
            parts = [f"{g}:{(v or 'present')}" for g,v,_ in members]
            reason = "Matched mechanism with " + ", ".join(parts)
            return ("R","RESISTANT", reason, [members], [], present_relevant)

    # no R
    if present_relevant:
        return ("", "RELEVANT GEN ELEMENT FOUND; R CRITERIA NOT MET", "", [], [], present_relevant)
    else:
        return ("", "NO GEN ELEMENT FOUND", "", [], [], present_relevant)

# ESC relevant helpers (for PW semantics override)
def is_esc_relevant(els: Set[Tuple[str, Optional[str]]]) -> bool:
    for g,v in els:
        gL = (g or "").lower(); vL = (v or "").lower()
        if gL == "pena":
            if vL in ("mosaic","a501v","a501t","a501p","60.001","10.001","34.001","72.001","18.001","237.001"): return True
            if re.match(r'^(10|18|34|60|72|237)\.\d+', vL): return True
        if gL == "porb1b" and (vL.startswith("g120") or vL.startswith("a121")): return True
        if gL == "mtrr_promoter" and (vL == "a-57del" or vL.endswith("del") or "variant" in vL): return True
    return False

# ==================== Column pruning ====================
def prune_tp_columns(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty: return df
    df = apply_exclude_list(df, 'TP')
    keep = {"sample_id","sample_key"}
    qc_re = re.compile(r"(depth|cov(?:erage|%)|breadth|busco|n50)", re.IGNORECASE)
    typing_re = re.compile(r"(ng[-_ ]?mast|ng[-_ ]?star|mlst|sequence[_ ]?type|porB|tbpB)", re.IGNORECASE)

    for c in df.columns:
        if c in keep: continue
        lc = str(c).lower()

        # Always keep typing + QC we care about
        if qc_re.search(lc) or typing_re.search(lc):
            keep.add(c); continue

        s = df[c].astype(str).fillna("").str.strip()
        nonempty = s[s != ""]

        # Drop columns that are entirely empty
        if nonempty.empty: 
            continue

        # Drop gs:// columns (>= 75% of non-empty values)
        if not nonempty.empty and (nonempty.str.match(GS_PREFIX).mean() >= 0.75):
            continue

        # Drop docker/image/container columns:
        docker_like_vals = nonempty.apply(lambda x: bool(DOCKER_RE.search(x)))
        if DOCKER_RE.search(str(c)) or (not nonempty.empty and docker_like_vals.mean() >= 0.80):
            continue

        # Otherwise keep
        keep.add(c)

    return df[[c for c in df.columns if c in keep]].copy()

def prune_final_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Remove empty/gs/docker columns after merge too."""
    df = apply_exclude_list(df, 'final')
    return drop_empty_like_columns(df, "final")

# ==================== Main ====================
def main():
    ap = argparse.ArgumentParser(description="Neisseria gonorrhoeae workflow comparator (NF vs TP/PW) with 485 mechanisms")
    ap.add_argument("--neissflow-tsv", type=Path, required=True)
    ap.add_argument("--theiaprok-tsv", type=Path, required=True)
    ap.add_argument("--fastq-tsv", type=Path, required=False)
    ap.add_argument("--pathogenwatch-zip", type=Path, required=False)
    ap.add_argument("--pw-rules-toml", type=Path, required=False, help="Optional aliases/synonyms only")
    ap.add_argument("--config-toml", type=Path, required=True, help="485.toml (canonical mechanisms)")
    ap.add_argument("--out-xlsx", type=Path, required=True)
    ap.add_argument("--out-tsv", type=Path, required=True)
    ap.add_argument("--verbose", action="store_true", help="print progress/debug logs")
    args = ap.parse_args()

    global VERBOSE
    VERBOSE = bool(getattr(args, "verbose", False))

    # Canonical mechanisms + alias shim
    drugs485, by_drug = load_485(args.config_toml)
    drugs = drugs485 or ["AZM","CRO","CFM","CIP","PEN","SPT","TCY","SMX"]
    aliases = load_aliases(args.pw_rules_toml)

    # Tables (ensure Terra headers recognized)
    nf = ensure_sample_id(read_table(args.neissflow_tsv), "NF")
    tp_raw = ensure_sample_id(read_table(args.theiaprok_tsv), "TP")
    fq = ensure_sample_id(read_table(args.fastq_tsv), "FASTQ") if args.fastq_tsv else pd.DataFrame()

    # Build robust manifest
    manifest = build_manifest(fq, tp_raw, nf)
    if manifest is None or manifest.empty:
        raise SystemExit("No samples found: FASTQ/TP/NF inputs are all empty or unreadable")

    # Prune TP aggressively before merge
    tp = prune_tp_columns(tp_raw)

    # Core manifest
    core = manifest[["sample_id","sample_key"]].drop_duplicates().copy()

    # Elements: NF + PW
    nf_idx = nf.set_index("sample_key") if not nf.empty else pd.DataFrame().set_index(pd.Index([]))
    nf_elems = { sk: elements_from_tokens(nf_row_to_tokens(row), aliases) for sk,row in nf_idx.iterrows() } if not nf.empty else {}

    # Parse PW JSON one time (tokens + per-drug profile + rules)
    pw_parsed = parse_pw_jsn(args.pathogenwatch_zip) if args.pathogenwatch_zip else {}
    # Build alias-token element sets from parsed tokens
    pw_elems = {}
    for sk, block in pw_parsed.items():
        toks = block.get("tokens") or []
        pw_elems[sk] = elements_from_tokens([str(t) for t in toks], aliases)

    # Evaluate both sides and assign
    for drug in drugs:
        du = drug.upper()
        for base in ("PW_AMR","PW_State","PW_Rules","PW_Evidence","NF_AMR","NF_State","NF_Evidence","Concordance","Evidence"):
            col = f"{base}_{du}"
            if col not in core.columns: core[col] = ""

        pw_results = []
        nf_results = []
        pw_rules_col = []
        for sk in core["sample_key"]:
            # NF side from inferred elements
            nf_code, nf_state, nf_reason, *_ = evaluate_drug(nf_elems.get(sk, set()), du, by_drug) if nf_elems else ("","","","",[],[])

            # PW side: prefer explicit resistanceProfile; else infer from tokens
            prof_entry = ((pw_parsed.get(sk) or {}).get("profile") or {}).get(du)
            rules_text = ""
            if prof_entry:
                st = prof_entry.get("state","").upper()
                dets = prof_entry.get("determinants") or []
                rules = prof_entry.get("rules") or []
                if rules:
                    rules_text = "; ".join(rules)

                if st == "RESISTANT":
                    pw_code = "R"; pw_state = "RESISTANT"
                elif st in ("NOT_FOUND","ABSENT","NONE",""):
                    pw_code = ""; pw_state = "NO GEN ELEMENT FOUND"
                else:
                    # Some signal present but not R (e.g., INTERMEDIATE/PRESENT)
                    pw_code = ""
                    pw_state = "RELEVANT GEN ELEMENT FOUND; R CRITERIA NOT MET" if dets else "NO GEN ELEMENT FOUND"

                # Evidence string from determinants
                parts = []
                for g,v,eff in dets:
                    if g and v:
                        parts.append(f"{g}:{v}" + (f"({eff})" if eff else ""))
                    elif g:
                        parts.append(f"{g}" + (f"({eff})" if eff else ""))
                pw_reason = "PW profile: " + ", ".join(parts) if parts else ""
            else:
                pw_code, pw_state, pw_reason, *_ = evaluate_drug(pw_elems.get(sk, set()), du, by_drug)

            # ESC override semantics when PW didn't call R
            if du in ("CRO","CFM") and (not prof_entry or (prof_entry and prof_entry.get("state","").upper() != "RESISTANT")):
                els_pw = pw_elems.get(sk, set())
                if pw_code != "R":
                    if is_esc_relevant(els_pw):
                        pw_state = "POTENTIAL DECREASED S (SEE EVIDENCE)"
                        pw_code = ""
                        if not pw_reason:
                            parts = [f"{g}:{v or 'present'}" for g,v in els_pw if (g.lower() in ('pena','porb1b','mtrr_promoter'))]
                            if parts:
                                pw_reason = "ESC-relevant elements: " + ", ".join(sorted(set(parts)))

            pw_results.append((pw_code, pw_state, pw_reason))
            nf_results.append((nf_code, nf_state, nf_reason))
            pw_rules_col.append(rules_text)

        core[f"PW_AMR_{du}"] = [x[0] for x in pw_results]
        core[f"PW_State_{du}"] = [x[1] for x in pw_results]
        core[f"PW_Evidence_{du}"] = [x[2] for x in pw_results]
        core[f"PW_Rules_{du}"] = pw_rules_col
        core[f"NF_AMR_{du}"] = [x[0] for x in nf_results]
        core[f"NF_State_{du}"] = [x[1] for x in nf_results]
        core[f"NF_Evidence_{du}"] = [x[2] for x in nf_results]

        conc = []
        ev = []
        for a,b,ep,en in zip(core[f"NF_AMR_{du}"], core[f"PW_AMR_{du}"], core[f"PW_Evidence_{du}"], core[f"NF_Evidence_{du}"]):
            if (a=="" and b=="") or (a=="" or b==""):
                conc.append("N/A")
            else:
                conc.append("CONCORDANT" if a==b else "DISCORDANT")
            parts = []
            if str(ep).strip(): parts.append(f"PW: {ep}")
            if str(en).strip(): parts.append(f"NF: {en}")
            ev.append("; ".join(parts))
        core[f"Concordance_{du}"] = conc
        core[f"Evidence_{du}"] = ev

    # Merge pruned TP (typing + QC)
    core = core.merge(tp, on=["sample_id","sample_key"], how="left")

    # Final tidy
    core = core.loc[:, ~core.columns.duplicated()].copy()
    core = core.rename(columns={"sample_id":"Sample_ID"})

    # Order: Sample_ID → NGMAST/NG-STAR → AMR blocks → other typing → QC → rest
    ngmast = [c for c in core.columns if re.search(r"(?i)ng[-_ ]?mast|ngmast", c)]
    ngstar = [c for c in core.columns if re.search(r"(?i)ng[-_ ]?star|ngstar", c)]
    typing_other = [c for c in core.columns if re.search(r"(?i)mlst|sequence[_ ]?type|porB|tbpB", c)
                    and c not in ngmast+ngstar+["Sample_ID"]]
    qc = [c for c in core.columns if re.search(r"(?i)(depth|cov(?:erage|%)|breadth|busco|n50)", c)]
    amr_blocks = []
    for du in drugs:
        amr_blocks += [f"PW_State_{du}", f"NF_State_{du}", f"Concordance_{du}", f"PW_Rules_{du}", f"Evidence_{du}"]
    front = ["Sample_ID"] + ngmast + ngstar + [c for c in amr_blocks if c in core.columns] + typing_other + qc
    front = [c for c in front if c in core.columns]

    # Prune lingering empty/gs/docker columns across the combined frame
    core = prune_final_columns(core)

    # Recompute final order after pruning
    front = [c for c in front if c in core.columns]
    rest = [c for c in core.columns if c not in front and c not in ("sample_key",)]
    core = core[front + rest]

    # Write outputs
    out_tsv = Path(args.out_tsv); out_xlsx = Path(args.out_xlsx)
    core.to_csv(out_tsv, sep="\t", index=False)
    with pd.ExcelWriter(out_xlsx, engine="xlsxwriter") as xw:
        core.to_excel(xw, sheet_name="combined", index=False)
        ws = xw.sheets["combined"]
        ws.autofilter(0,0,len(core), len(core.columns)-1); ws.freeze_panes(1,1)
        grey = xw.book.add_format({"bg_color":"#D9D9D9"})
        for j,name in enumerate(core.columns):
            if name.startswith("Concordance_"):
                ws.conditional_format(1, j, len(core), j, {"type":"cell","criteria":"==","value":"\"N/A\"","format":grey})
    log("Wrote:", out_tsv, out_xlsx)

if __name__ == "__main__":
    main()
