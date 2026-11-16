#!/usr/bin/env python3
"""
PRISM Isolate Report Generator v3
Generates a single self-contained HTML report per isolate.

Usage:
    python generate_isolate_report.py \
        --sample AF5_rescued \
        --runs_dir runs/ \
        --output AF5_rescued_report.html
"""

import argparse
import base64
import json
import os
import re
import glob
from datetime import datetime


# ── File helpers ──────────────────────────────────────────────────────────────

def read_file(path):
    if not path or not os.path.exists(path):
        return None
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()

def read_binary_b64(path):
    if not path or not os.path.exists(path):
        return None
    with open(path, "rb") as f:
        return base64.b64encode(f.read()).decode("utf-8")

def find_first(patterns):
    for p in patterns:
        matches = glob.glob(p)
        if matches:
            return matches[0]
    return None


# ── Data parsers ──────────────────────────────────────────────────────────────

def parse_assembly_info(path):
    content = read_file(path)
    if not content:
        return []
    contigs = []
    for line in content.strip().split("\n"):
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) >= 5:
            try:
                contigs.append({
                    "name":     parts[0],
                    "length":   int(parts[1]),
                    "coverage": float(parts[2]),
                    "circular": parts[3] == "Y",
                    "repeat":   parts[4] == "Y",
                })
            except:
                pass
    return contigs

def parse_quast(path):
    content = read_file(path)
    if not content:
        return {}
    result = {}
    for line in content.strip().split("\n"):
        parts = line.split("\t")
        if len(parts) == 2 and parts[0] != "Assembly":
            result[parts[0]] = parts[1]
    return result

def parse_checkm2(path):
    content = read_file(path)
    if not content:
        return {}
    lines = [l for l in content.strip().split("\n") if not l.startswith("#")]
    if len(lines) < 2:
        return {}
    headers = lines[0].split("\t")
    values  = lines[1].split("\t")
    return dict(zip(headers, values))

def parse_busco(path):
    content = read_file(path)
    if not content:
        return {}
    result = {}
    m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%", content)
    if m:
        result["complete"]   = float(m.group(1))
        result["single"]     = float(m.group(2))
        result["duplicated"] = float(m.group(3))
        result["fragmented"] = float(m.group(4))
        result["missing"]    = float(m.group(5))
    for val, label in re.findall(r"\t(\d+)\t(.+)", content):
        result[label.strip()] = int(val)
    return result

def parse_bakta_txt(path):
    content = read_file(path)
    if not content:
        return {}
    result = {}
    for line in content.strip().split("\n"):
        if ":" in line:
            k, _, v = line.partition(":")
            result[k.strip()] = v.strip()
    return result

def parse_vsearch(path):
    content = read_file(path)
    if not content:
        return []
    hits = []
    for line in content.strip().split("\n"):
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) >= 3:
            tax_parts = parts[1].split(" ", 1)
            taxonomy = tax_parts[1] if len(tax_parts) > 1 else parts[1]
            try:
                hits.append({
                    "query":    parts[0].split()[0],
                    "taxonomy": taxonomy,
                    "identity": float(parts[2]),
                })
            except:
                pass
    return hits

def parse_nanoq(path):
    content = read_file(path)
    if not content:
        return {}
    try:
        return json.loads(content)
    except:
        return {}

def parse_microbeannotator(path):
    content = read_file(path)
    if not content:
        return []
    rows = []
    lines = content.strip().split("\n")
    if not lines:
        return []
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) >= 4:
            try:
                rows.append({
                    "module":       parts[0],
                    "name":         parts[1],
                    "pathway":      parts[2],
                    "group":        parts[3],
                    "completeness": float(parts[-1]),
                })
            except:
                pass
    return rows


def parse_rgi(path):
    """Parse RGI/CARD results: all hits plus the Perfect/Strict subset."""
    empty = {"strict": [], "loose_count": 0, "hits": []}
    if not path or not os.path.exists(path):
        return empty
    strict, hits = [], []
    loose_count = 0
    try:
        with open(path) as f:
            next(f)
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 17:
                    continue
                try:
                    ident = float(p[9])
                except ValueError:
                    ident = None
                hit = {"gene": p[8], "cutoff": p[5], "identity": p[9],
                       "ident": ident, "drug_class": p[14],
                       "mechanism": p[15], "family": p[16]}
                hits.append(hit)
                if p[5] in ("Perfect", "Strict"):
                    strict.append(hit)
                else:
                    loose_count += 1
    except Exception:
        return empty
    return {"strict": strict, "loose_count": loose_count, "hits": hits}


def hbar_js(div_id, labels, series, xtitle, left=230):
    """Horizontal (stacked) Plotly bar chart. series = [(name, values, colour)]."""
    traces = []
    for name, vals, col in series:
        traces.append({
            "x": vals, "y": labels, "name": name, "type": "bar",
            "orientation": "h", "marker": {"color": col, "opacity": 0.88},
            "hovertemplate": "<b>%{y}</b><br>" + name + ": %{x}<extra></extra>"})
    layout = {
        "barmode": "stack", "paper_bgcolor": "transparent",
        "plot_bgcolor": "#2a2a3d",
        "font": {"family": "Space Grotesk", "color": "#aaaacc", "size": 11},
        "xaxis": {"gridcolor": "#333355", "title": {"text": xtitle},
                  "tickfont": {"color": "#aaaacc"}},
        "yaxis": {"gridcolor": "#333355", "automargin": True,
                  "tickfont": {"color": "#e0e0f0", "size": 10}},
        "margin": {"t": 20, "r": 30, "b": 50, "l": left}, "bargap": 0.25,
        "showlegend": len(series) > 1,
        "legend": {"orientation": "h", "y": 1.1}}
    body = (json.dumps(div_id) + "," + json.dumps(traces) + ","
            + json.dumps(layout))
    body = body.replace("</", "<\\/")
    return ("<script>(function(){Plotly.newPlot(" + body
            + ",{responsive:true,displayModeBar:false});})();</script>")


COLLAPSE_CSS = """
.tool-header{cursor:pointer;position:relative;padding-right:28px;user-select:none}
.tool-header::after{content:"▾";position:absolute;right:2px;top:2px;color:var(--text2);font-size:16px}
.tool-block.collapsed>.tool-header::after{content:"▸"}
.tool-block.collapsed>*:not(.tool-header){display:none}
.tool-block.collapsed>.tool-header{margin-bottom:0}
.collapse-bar{display:flex;gap:8px;margin:0 0 1rem}
.collapse-bar button{background:var(--bg3);color:var(--text2);border:1px solid var(--border);border-radius:6px;padding:4px 12px;font-size:0.78rem;cursor:pointer}
.collapse-bar button:hover{color:var(--text)}
"""

COLLAPSE_JS = """<script>
(function(){
  var blocks=[].slice.call(document.querySelectorAll('.tool-block')).filter(function(b){
    return b.querySelector(':scope > .tool-header');});
  function resizePlots(b){
    if(!window.Plotly) return;
    [].slice.call(b.querySelectorAll('.js-plotly-plot')).forEach(function(p){Plotly.Plots.resize(p);});
  }
  function setState(b,collapsed){
    b.classList.toggle('collapsed',collapsed);
    if(!collapsed) resizePlots(b);
  }
  blocks.forEach(function(b){
    b.querySelector(':scope > .tool-header').addEventListener('click',function(e){
      if(e.target.closest('a,button,summary')) return;
      setState(b,!b.classList.contains('collapsed'));
    });
  });
  function expandFor(hash){
    if(!hash) return;
    var el=document.getElementById(hash.replace('#',''));
    if(!el) return;
    var b=el.closest('.tool-block');
    if(b && b.classList.contains('collapsed')) setState(b,false);
  }
  window.addEventListener('hashchange',function(){expandFor(location.hash);});
  document.addEventListener('click',function(e){
    var a=e.target.closest('a.sb-link'); if(a) expandFor(a.getAttribute('href'));
  });
  var bar=document.getElementById('collapseBar');
  if(bar){
    bar.innerHTML='<button id="expAll">Expand all</button><button id="colAll">Collapse all</button>';
    document.getElementById('expAll').onclick=function(){blocks.forEach(function(b){setState(b,false);});};
    document.getElementById('colAll').onclick=function(){blocks.forEach(function(b){setState(b,true);});};
  }
})();
</script>"""


def parse_eggnog(path):
    """Parse eggNOG-mapper annotations — return COG category counts and GO term count."""
    if not path or not os.path.exists(path):
        return {"cog_counts": {}, "go_count": 0, "kegg_count": 0, "annotated": 0}
    cog_counts = {}
    go_count = 0
    kegg_count = 0
    annotated = 0
    try:
        with open(path) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                parts = line.strip().split("\t")
                if len(parts) < 12:
                    continue
                annotated += 1
                # COG category — column 6 (0-indexed)
                cog = parts[6] if len(parts) > 6 else "-"
                if cog and cog != "-":
                    for c in cog:
                        cog_counts[c] = cog_counts.get(c, 0) + 1
                # GO terms — column 9
                go = parts[9] if len(parts) > 9 else ""
                if go and go != "-":
                    go_count += len(go.split(","))
                # KEGG KO — column 11
                ko = parts[11] if len(parts) > 11 else ""
                if ko and ko != "-":
                    kegg_count += 1
    except Exception:
        pass
    return {
        "cog_counts": cog_counts,
        "go_count": go_count,
        "kegg_count": kegg_count,
        "annotated": annotated,
    }


def parse_interproscan(path):
    """Parse InterProScan TSV: hits per database, GO count, top families."""
    empty = {"db_counts": {}, "go_count": 0, "unique_proteins": 0,
             "top_interpro": [], "top_pfam": []}
    if not path or not os.path.exists(path):
        return empty
    db_counts = {}
    go_terms = set()
    proteins = set()
    ipr = {}
    pfam = {}
    try:
        with open(path) as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                prot = parts[0]
                proteins.add(prot)
                db = parts[3]
                db_counts[db] = db_counts.get(db, 0) + 1
                if len(parts) > 12 and parts[11] not in ("", "-"):
                    ipr.setdefault((parts[11], parts[12]), set()).add(prot)
                if db == "Pfam" and len(parts) > 5:
                    pfam.setdefault((parts[4], parts[5]), set()).add(prot)
                if len(parts) > 13 and parts[13]:
                    for go in parts[13].split("|"):
                        if go.startswith("GO:"):
                            go_terms.add(go)
    except Exception:
        return empty

    def top(d, n=15):
        rows = [(k[0], k[1], len(v)) for k, v in d.items()]
        rows.sort(key=lambda r: (-r[2], r[0]))
        return rows[:n]

    return {"db_counts": db_counts, "go_count": len(go_terms),
            "unique_proteins": len(proteins),
            "top_interpro": top(ipr), "top_pfam": top(pfam)}


def inline_svg(path):
    content = read_file(path)
    if not content:
        return ""
    content = re.sub(r'<\?xml[^>]*\?>', '', content)
    content = re.sub(r'<!DOCTYPE[^>]*>', '', content)
    return content.strip()

def steal_metacerberus_sunburst(path):
    """
    Extract the div+script from MetaCerberus sunburst HTML.
    Removes html/head/body/H1 tags and both plotly script tags.
    The div already has inline Plotly.newPlot() call with full data.
    """
    content = read_file(path)
    if not content:
        return ""
    # Remove local plotly script tag
    content = re.sub(r'<script[^>]*src=["\']plotly[^"\']*\.min\.js["\'][^>]*>\s*</script>', '', content)
    # Remove CDN plotly script tag
    content = re.sub(r'<script[^>]*src=["\']https://cdn\.plot\.ly[^"\']*["\'][^>]*></script>', '', content)
    # Remove html, head, body, H1 tags
    content = re.sub(r'<html[^>]*>|</html>', '', content)
    content = re.sub(r'<head[^>]*>.*?</head>', '', content, flags=re.DOTALL)
    content = re.sub(r'<body[^>]*>|</body>', '', content)
    content = re.sub(r'<H1[^>]*>.*?</H1>', '', content, flags=re.DOTALL)
    content = re.sub(r'<meta[^>]*>', '', content)
    # Fix the div height — make it fill container
    content = re.sub(
        r'style="height:100%; width:100%;"',
        'style="height:520px; width:100%;"',
        content
    )
    # Override paper_bgcolor and plot_bgcolor to match dark theme
    content = content.replace('"paper_bgcolor": "white"', '"paper_bgcolor": "transparent"')
    content = content.replace('"plot_bgcolor": "#E5ECF6"', '"plot_bgcolor": "transparent"')
    content = content.replace('"color": "#2a3f5f"', '"color": "#e0e0f0"')
    return content.strip()


# ── Formatting helpers ────────────────────────────────────────────────────────

def fmt_bp(x):
    try:
        x = int(x)
    except:
        return str(x)
    if x >= 1_000_000:
        return f"{x/1_000_000:.2f} Mb"
    elif x >= 1_000:
        return f"{x/1_000:.1f} kb"
    return f"{x} bp"

def assembly_stats(contigs):
    if not contigs:
        return 0, 0, 0, 0, 0
    total_len = sum(c["length"] for c in contigs)
    sorted_len = sorted([c["length"] for c in contigs], reverse=True)
    cumsum = 0
    n50 = 0
    for l in sorted_len:
        cumsum += l
        if cumsum >= total_len / 2:
            n50 = l
            break
    mean_cov = sum(c["length"] * c["coverage"] for c in contigs) / total_len
    largest  = max(c["length"] for c in contigs)
    return total_len, n50, mean_cov, largest, len(contigs)

def assembly_health(n50, mean_cov, completeness):
    try:
        comp = float(completeness or 0)
    except:
        comp = 0
    if n50 >= 1_000_000 and mean_cov >= 100 and comp >= 80:
        return "excellent", "#6AB321", \
            "Outstanding assembly.", \
            f"N50 of {fmt_bp(n50)} at {mean_cov:.0f}× mean coverage with {comp:.1f}% completeness. Downstream results are highly trustworthy."
    elif n50 >= 500_000 and mean_cov >= 50 and comp >= 70:
        return "good", "#0750D4", \
            "Solid assembly.", \
            f"N50 of {fmt_bp(n50)} at {mean_cov:.0f}× coverage. Results are reliable."
    elif n50 >= 100_000 and mean_cov >= 30:
        return "fair", "#FE8403", \
            "Moderate assembly.", \
            f"N50 of {fmt_bp(n50)} at {mean_cov:.0f}× coverage. Interpret results with some caution."
    else:
        if mean_cov < 30:
            return "poor", "#F42E2A", \
                "Low coverage.", \
                f"Mean coverage is only {mean_cov:.0f}× (N50 {fmt_bp(n50)}, {comp:.1f}% completeness). Too little data for a reliable assembly, so this isolate likely needs more sequencing. Treat all downstream results as preliminary."
        return "fair", "#FE8403", \
            "Fragmented assembly.", \
            f"N50 of {fmt_bp(n50)} at {mean_cov:.0f}× coverage with {comp:.1f}% completeness. Coverage is ample, so the fragmentation more likely reflects short reads or repeats than too little data. Gene content is likely well represented, but contig structure, plasmids and gene neighbourhoods are not reliable."

def taxonomy_lineage(vsearch_hits):
    if not vsearch_hits:
        return [], 0
    tax = vsearch_hits[0]["taxonomy"]
    identity = vsearch_hits[0]["identity"]
    parts = [p.strip() for p in tax.split(";")]
    labels = ["Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
    import re
    cleaned = []
    for p in parts:
        low = p.lower()
        if "metagenome" in low or low.startswith("uncultured") or low.startswith("unidentified"):
            p = "unresolved"
        elif re.match(r"^UCG-[0-9]+$", p):
            p = p + " (uncultured group)"
        cleaned.append(p)
    parts = cleaned
    return list(zip(labels[:len(parts)], parts)), identity


# ── Rainbow colours ───────────────────────────────────────────────────────────

# 8 rainbow colours for stat cards (PRISM motif)
RAINBOW_8 = [
    ("#FADD00", "#3a3000"),  # yellow
    ("#F5A623", "#3a2800"),  # amber
    ("#FE8403", "#3a1e00"),  # orange
    ("#F42E2A", "#3a0a0a"),  # red
    ("#6AB321", "#1a2e0a"),  # green
    ("#00B4D8", "#00263d"),  # cyan
    ("#0750D4", "#021040"),  # blue
    ("#3E2B7F", "#16102e"),  # purple
]

# 6 translucent rainbow colours for NanoQ cards
RAINBOW_6_TRANSLUCENT = [
    ("rgba(250,221,0,0.15)",  "#FADD00"),
    ("rgba(254,132,3,0.15)",  "#FE8403"),
    ("rgba(244,46,42,0.15)",  "#F42E2A"),
    ("rgba(106,179,33,0.15)", "#6AB321"),
    ("rgba(7,80,212,0.15)",   "#0750D4"),
    ("rgba(62,43,127,0.15)",  "#3E2B7F"),
]


# ── HTML generation ───────────────────────────────────────────────────────────

def parse_mash(path):
    """Closest reference by Mash distance (first row of distances.sorted.tsv)."""
    if not path or not os.path.exists(path):
        return None
    try:
        with open(path) as f:
            line = f.readline().strip()
        parts = line.split("\t")
        if len(parts) < 3:
            return None
        return {"ref": os.path.basename(parts[1]), "dist": float(parts[2])}
    except Exception:
        return None


def parse_orthofinder(outdir, bakta_tsv):
    """Summarise OrthoFinder results for the isolate and list genes with no homolog in the references."""
    import glob
    import re
    res = glob.glob(os.path.join(outdir, "input", "OrthoFinder", "Results_*"))
    if not res:
        return None
    res = sorted(res)[-1]
    stats_dir = os.path.join(res, "Comparative_Genomics_Statistics")
    overall = {}
    per = {}
    try:
        with open(os.path.join(stats_dir, "Statistics_Overall.tsv")) as f:
            for line in f:
                m = re.match(r"^(.*?)[\t ]+([0-9.]+)\s*$", line)
                if m:
                    overall[m.group(1).strip()] = m.group(2)
        with open(os.path.join(stats_dir, "Statistics_PerSpecies.tsv")) as f:
            lines = f.read().split("\n")
        names = [h for h in lines[0].split("\t") if h.strip()]
        i = names.index("isolate")
        for line in lines[1:]:
            if not line.strip():
                break
            parts = line.split("\t")
            vals = parts[1:]
            if len(vals) > i:
                per[parts[0].strip()] = vals[i]
    except Exception:
        return None

    ann = {}
    try:
        with open(bakta_tsv) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) >= 8:
                    ann[p[5]] = {"contig": p[0], "product": p[7]}
    except Exception:
        pass

    def read_cols(path):
        with open(path) as f:
            rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
        return rows[0], rows[1:]

    genes = []
    try:
        hdr, rows = read_cols(os.path.join(res, "Orthogroups", "Orthogroups_UnassignedGenes.tsv"))
        i = hdr.index("isolate")
        for r in rows:
            if len(r) > i and r[i].strip():
                for g in r[i].split(","):
                    genes.append({"gene": g.strip(), "og": r[0], "kind": "No homolog in references"})
        hdr, rows = read_cols(os.path.join(res, "Orthogroups", "Orthogroups.tsv"))
        i = hdr.index("isolate")
        for r in rows:
            others = [c for j, c in enumerate(r) if j >= 1 and j != i and c.strip()]
            if len(r) > i and r[i].strip() and not others:
                for g in r[i].split(","):
                    genes.append({"gene": g.strip(), "og": r[0], "kind": "Isolate-only orthogroup"})
    except Exception:
        return None

    for g in genes:
        a = ann.get(g["gene"], {})
        g["product"] = a.get("product", "-")
        g["contig"] = a.get("contig", "-")
        g["hypo"] = g["product"].lower().startswith("hypothetical") if g["gene"] in ann else None
    return {"overall": overall, "per": per, "genes": genes}


def parse_ref_names(path):
    """Map assembly accession -> organism name from NCBI's assembly_data_report.jsonl."""
    names = {}
    if not path or not os.path.exists(path):
        return names
    try:
        with open(path) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                r = json.loads(line)
                acc = r.get("accession")
                org = (r.get("organism") or {}).get("organismName")
                if acc and org:
                    names[acc] = org
    except Exception:
        pass
    return names


def parse_species_tree(outdir, ref_names, sample):
    """OrthoFinder rooted species tree with readable leaf labels."""
    import glob
    import re
    res = glob.glob(os.path.join(outdir, "input", "OrthoFinder", "Results_*", "Species_Tree", "SpeciesTree_rooted.txt"))
    if not res:
        return None
    try:
        with open(sorted(res)[-1]) as f:
            nwk = f.read().strip()
    except Exception:
        return None

    def sub(m):
        pre, leaf = m.group(1), m.group(2)
        if leaf == "isolate":
            new = sample + "_this_isolate"
        else:
            mm = re.match(r"^(GC[AF]_[0-9]+\.[0-9]+)", leaf)
            if mm:
                acc = mm.group(1)
                org = re.sub(r"[^A-Za-z0-9._-]+", "_", ref_names.get(acc, "reference"))
                new = org + "_" + acc
            else:
                new = leaf
        return pre + new

    return re.sub(r"([(,])([^(),:;]+)(?=:)", sub, nwk)


def parse_mc_rollup(path):
    """Parse MetaCerberus KEGG rollup counts into {level: [(name, count), ...]}."""
    import re
    if not path or not os.path.exists(path):
        return None
    levels = {1: [], 2: [], 3: []}
    try:
        with open(path) as f:
            for line in f:
                m = re.match(r"^\s*lvl([0-9]+):\s*(.*?)\s+([0-9]+)\s+([0-9]+)\s*$", line.rstrip("\n"))
                if m:
                    lvl = int(m.group(1))
                    if lvl in levels:
                        name = re.sub(r"\s*\[PATH:[^\]]*\]", "", m.group(2)).strip()
                        levels[lvl].append((name, int(m.group(4))))
    except Exception:
        return None
    return levels if (levels[1] or levels[2]) else None


def parse_gtdbtk(outdir):
    import csv
    for name in ("gtdbtk.bac120.summary.tsv", "gtdbtk.ar53.summary.tsv"):
        path = os.path.join(outdir, name)
        if not os.path.exists(path):
            continue
        with open(path, newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        if not rows:
            continue
        r = rows[0]
        ranks = []
        for part in (r.get("classification") or "").split(";"):
            part = part.strip()
            if "__" in part:
                code, nm = part.split("__", 1)
                ranks.append((code, nm.strip()))
        keys = {"method": "classification_method", "note": "note",
                "closest_ref": "closest_genome_reference",
                "closest_ani": "closest_genome_ani",
                "closest_af": "closest_genome_af", "msa": "msa_percent",
                "ttable": "translation_table", "red": "red_value",
                "warnings": "warnings"}
        out = {k: r.get(v, "") for k, v in keys.items()}
        out["ranks"] = ranks
        return out
    return {}


def parse_fastq_stats(path):
    """Read count, bases, N50, mean and shortest read of a gzipped FASTQ."""
    import gzip
    if not path or not os.path.exists(path):
        return {}
    lengths = []
    try:
        with gzip.open(path, "rt") as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    lengths.append(len(line.rstrip("\n")))
    except Exception:
        return {}
    if not lengths:
        return {}
    lengths.sort(reverse=True)
    total = sum(lengths)
    acc = 0
    n50 = 0
    for ln in lengths:
        acc += ln
        if acc >= total / 2:
            n50 = ln
            break
    return {"reads": len(lengths), "bases": total, "n50": n50,
            "shortest": lengths[-1], "mean": round(total / len(lengths))}


def read_basecall_model(path):
    """Basecall model from the first read header RG tag, if present."""
    import gzip
    try:
        with gzip.open(path, "rt") as fh:
            header = fh.readline()
    except Exception:
        return ""
    for field in header.split("\t"):
        if field.startswith("RG:Z:"):
            rg = field[5:].strip()
            return rg.split("_", 1)[1] if "_" in rg else rg
    return ""


def generate_html(sample, data):
    contigs   = data["contigs"]
    quast     = data["quast"]
    checkm2   = data["checkm2"]
    busco     = data["busco"]
    bakta     = data["bakta"]
    vsearch   = data["vsearch"]
    nanoq     = data["nanoq"]
    nanoplot_html = data["nanoplot_html"]
    bakta_svg = data["bakta_svg"]
    quast_html = data["quast_html"]
    ani_raw   = data["ani"]
    tree_nwk  = data["tree_nwk"]
    mc_kegg_html = data["mc_kegg_html"]
    mc_foam_html = data["mc_foam_html"]
    ma_modules   = data["ma_modules"]
    ma_heatmap_b64 = data["ma_heatmap_b64"]
    ma_barplot_b64 = data["ma_barplot_b64"]
    rgi          = data["rgi"]
    eggnog       = data["eggnog"]
    ips          = data["interproscan"]
    mash         = data.get("mash")
    of           = data.get("orthofinder")

    total_len, n50, mean_cov, largest, n_contigs = assembly_stats(contigs)
    completeness  = checkm2.get("Completeness", "—")
    contamination = checkm2.get("Contamination", "—")
    gc = quast.get("GC (%)", bakta.get("GC", "—"))
    hyp_n  = int(bakta.get("hypotheticals", 0) or 0)
    cds_n  = int(bakta.get("CDSs", 1) or 1)
    hyp_pct = round(hyp_n / cds_n * 100, 1) if cds_n > 0 else 0

    health_level, health_col, health_headline, health_subtext = \
        assembly_health(n50, mean_cov, completeness)

    lineage, tax_identity = taxonomy_lineage(vsearch)
    genus   = lineage[-2][1] if len(lineage) >= 2 else "Unknown"
    species = lineage[-1][1] if lineage else "Unknown"
    now = datetime.now().strftime("%Y-%m-%d %H:%M")

    # ── Rainbow stat cards ──
    stat_cards_data = [
        ("Genome size",    fmt_bp(total_len)),
        ("N50",            fmt_bp(n50)),
        ("Contigs",        str(n_contigs)),
        ("Largest contig", fmt_bp(largest)),
        ("Mean coverage",  f"{mean_cov:.1f}×"),
        ("GC content",     f"{gc}%"),
        ("Completeness",   f"{completeness}%"),
        ("Contamination",  f"{contamination}%"),
    ]
    stat_cards_html = ""
    for i, (label, val) in enumerate(stat_cards_data):
        fg, bg = RAINBOW_8[i]
        stat_cards_html += f'<div class="stat-card" style="border-color:{fg};background:{bg}"><span class="stat-val" style="color:{fg}">{val}</span><span class="stat-lab">{label}</span></div>\n'

    # ── NanoQ rainbow cards ──
    # ── Basecalling and read filtering notes ──
    filt = data.get("filt_stats") or {}
    model = data.get("basecall_model") or ""
    if model:
        seq_desc = ("Raw reads were basecalled with the model <code>" + model
                    + "</code> (taken from the read headers).")
    else:
        seq_desc = ("The basecalling model was not recorded in the read "
                    "headers of this sample.")
    seq_desc += (" Read-level statistics were computed with NanoQ 0.10.0 on "
                 "the input FASTQ, before assembly.")
    filt_html = ""
    n_all = nanoq.get("reads", 0) if nanoq else 0
    if filt and n_all:
        pct_r = 100 * filt["reads"] / n_all
        pct_b = 100 * filt["bases"] / max(nanoq.get("bases", 1), 1)
        filt_cards = [
            ("Reads kept", f"{filt['reads']:,}"),
            ("Read N50", fmt_bp(filt["n50"])),
            ("Mean length", f"{filt['mean']:,} bp"),
            ("Shortest read", f"{filt['shortest']:,} bp"),
            ("Total bases", fmt_bp(filt["bases"])),
        ]
        cards = ""
        for label, val in filt_cards:
            cards += ('<div class="nq-card" style="background:var(--bg2);'
                      'border-color:var(--border)"><span class="nq-val" '
                      'style="color:var(--text)">' + val + '</span>'
                      '<span class="nq-lab">' + label + '</span></div>')
        filt_html = (
            '<div class="sec-desc" style="margin-top:0.8rem">Reads were '
            'filtered with Filtlong before assembly: <strong>'
            + f"{filt['reads']:,}" + '</strong> of ' + f"{n_all:,}"
            + ' reads (' + f"{pct_r:.0f}" + '%) and ' + f"{pct_b:.0f}"
            + '% of the bases were kept. The statistics below describe the '
            'reads that were assembled.</div><div class="nanoq-grid">'
            + cards + '</div>')
    elif nanoq and n_all:
        thr = (nanoq.get("length_thresholds") or {}).get("1000")
        short_txt = ""
        if thr is not None:
            short_txt = (" " + f"{100 * (1 - thr / n_all):.0f}"
                         + "% of the reads are shorter than 1 kb.")
        filt_html = (
            '<div class="sec-desc" style="margin-top:0.8rem">No read '
            'filtering was applied: all ' + f"{n_all:,}"
            + ' reads were used for assembly.' + short_txt + '</div>')
    nanoq_html = ""
    if nanoq:
        cards = [
            ("Total reads",  f"{nanoq.get('reads',0):,}"),
            ("Read N50",     fmt_bp(nanoq.get("n50", 0))),
            ("Mean length",  f"{nanoq.get('mean_length',0):,} bp"),
            ("Mean quality", f"Q{nanoq.get('mean_quality',0):.1f}"),
            ("Longest read", fmt_bp(nanoq.get("longest", 0))),
            ("Total bases",  fmt_bp(nanoq.get("bases", 0))),
        ]
        nanoq_html = '<div class="nanoq-grid">'
        for i, (label, val) in enumerate(cards):
            bg, fg = RAINBOW_6_TRANSLUCENT[i]
            nanoq_html += f'<div class="nq-card" style="background:{bg};border-color:{fg}40"><span class="nq-val" style="color:{fg}">{val}</span><span class="nq-lab">{label}</span></div>'
        nanoq_html += '</div>'

    # ── Contig table ──
    contig_rows = ""
    for c in sorted(contigs, key=lambda x: -x["length"]):
        circ = '<span class="badge badge-circ">● Circular</span>' if c["circular"] else '<span class="badge badge-lin">Linear</span>'
        rpt  = '<span class="badge badge-rpt">Repeat</span>' if c["repeat"] else ""
        cov_flag = ""
        if c["coverage"] > mean_cov * 1.5:
            cov_flag = ' <span class="badge badge-high">↑ High</span>'
        elif c["coverage"] < mean_cov * 0.5:
            cov_flag = ' <span class="badge badge-low">↓ Low</span>'
        contig_rows += f"""<tr>
            <td class="td-name">{c['name']}</td>
            <td class="td-num">{fmt_bp(c['length'])}</td>
            <td class="td-num">{c['coverage']:.1f}×{cov_flag}</td>
            <td>{circ}</td>
            <td>{rpt}</td>
        </tr>"""

    # ── Taxonomy breadcrumb ──
    bc_html = ""
    if lineage:
        items = []
        for label, val in lineage:
            items.append(f'<div class="bc-item"><div class="bc-label">{label}</div><div class="bc-val">{val}</div></div>')
        bc_html = '<div class="breadcrumb">' + '<div class="bc-sep">›</div>'.join(items) + '</div>'

    # ── ANI ──
    ref_taxon = (read_file("prism_outputs/08_taxonomy/references/taxon_used.txt") or "").strip()
    if not ref_taxon or ref_taxon == "none":
        ref_taxon = genus
    ani_html = ""
    if ani_raw is not None:
        ani_lines = [l for l in (ani_raw or "").strip().split("\n") if l.strip()]
        parts = ani_lines[0].split("\t") if ani_lines else []
        hit = None
        if len(parts) >= 3:
            try:
                hit = (os.path.basename(parts[1]), float(parts[2]))
            except ValueError:
                hit = None
        if hit:
            ref, ani_val = hit
            flag = "Same species — ANI ≥ 95%" if ani_val >= 95 else f"Below species threshold (ANI = {ani_val:.2f}%)"
            cls  = "ani-same" if ani_val >= 95 else "ani-diff"
            ani_html = f"""<div class="ani-box {cls}">
                <div class="ani-val-big">{ani_val:.2f}%</div>
                <div>
                    <div class="ani-title">Closest reference: {ref}</div>
                    <div class="ani-desc">{flag}</div>
                </div>
            </div>"""
        else:
            mash_txt = ""
            if mash:
                mash_txt = f" The closest reference by Mash distance was <em>{mash['ref']}</em> (distance {mash['dist']:.3f}, roughly {100 * (1 - mash['dist']):.0f}% identity)."
            ani_html = f"""<div class="ani-box ani-novel">
                <div class="ani-icon">🔬</div>
                <div>
                    <div class="ani-title">No FastANI hit above the detection limit</div>
                    <div class="ani-desc">FastANI found no reference genome above its detection limit (roughly 80% ANI) for <em>{sample}</em>.{mash_txt} A genome this distant from every available RefSeq reference cannot be placed at species level by ANI. Treat the 16S-based placement (lowest informative rank: <em>{ref_taxon}</em>) as the working identification.{' See the GTDB-Tk section below for the phylogenomic placement.' if data.get('gtdbtk') else ' Consider a phylogenomic placement (for example GTDB-Tk) to resolve it.'}</div>
                </div>
            </div>"""

    # ── GTDB-Tk ──
    gtdb = data.get("gtdbtk") or {}
    gtdb_section = ""
    gtdb_link = ""
    if gtdb and gtdb.get("ranks"):
        from html import escape as _esc
        rank_names = {"d": "Domain", "p": "Phylum", "c": "Class", "o": "Order",
                      "f": "Family", "g": "Genus", "s": "Species"}
        def _na(v):
            return (not v) or str(v).strip().upper() == "N/A"
        rank_rows = ""
        for code, nm in gtdb["ranks"]:
            if nm:
                shown = _esc(nm)
                if code in ("g", "s"):
                    shown = "<em>" + shown + "</em>"
            else:
                shown = '<span style="opacity:.6">not assigned</span>'
            rank_rows += ("<tr><td>" + rank_names.get(code, code)
                          + "</td><td>" + shown + "</td></tr>")
        named = [(c, n) for c, n in gtdb["ranks"] if n]
        species_name = dict(gtdb["ranks"]).get("s", "")
        closest_txt = ""
        if not _na(gtdb.get("closest_ref")):
            closest_txt = (" Closest GTDB reference genome: <code>"
                           + _esc(gtdb["closest_ref"]) + "</code> (ANI "
                           + _esc(str(gtdb.get("closest_ani"))) + "%, aligned fraction "
                           + _esc(str(gtdb.get("closest_af"))) + ").")
        if species_name:
            verdict = ("Assigned to GTDB species <em>" + _esc(species_name)
                       + "</em> by whole-genome ANI (95% species threshold)."
                       + closest_txt
                       + " Names with a placeholder code (<em>sp</em> plus digits) are GTDB"
                       + " working names for genomes without a formally published name.")
        elif named:
            lc, ln = named[-1]
            verdict = ("Placed in " + rank_names.get(lc, lc).lower() + " <em>" + _esc(ln)
                       + "</em>, but no GTDB species reference reaches the 95% ANI threshold, so <em>"
                       + sample + "</em> is a candidate novel species within this lineage."
                       + " Confirm with a dedicated comparison before describing it.")
        else:
            verdict = "GTDB-Tk could not assign a lineage."
        stat_rows = ""
        for label, key, suffix in (("Classification method", "method", ""),
                                   ("Marker alignment (MSA)", "msa", "%"),
                                   ("Translation table", "ttable", ""),
                                   ("RED value", "red", "")):
            v = gtdb.get(key)
            if not _na(v):
                stat_rows += ("<tr><td>" + label + "</td><td>"
                              + _esc(str(v)) + suffix + "</td></tr>")
        warn_txt = ""
        if not _na(gtdb.get("warnings")):
            warn_txt = ('<div class="source-note">GTDB-Tk warnings: '
                        + _esc(gtdb["warnings"]) + "</div>")
        gtdb_link = '<a href="#gtdb" class="sb-link"><div class="sb-dot"></div>GTDB-Tk</a>'
        gtdb_section = f"""
<div id="gtdb" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">8c</span>
    <div>
      <div class="tool-name">GTDB-Tk — phylogenomic classification</div>
      <div class="tool-desc">The genome was placed on the Genome Taxonomy Database reference tree using 120 conserved bacterial marker genes (GTDB release 232). GTDB taxonomy is based on genome phylogeny and can differ from NCBI names, so lineage names here may not match the reference lists used elsewhere in this report.</div>
    </div>
  </div>
  <div class="ani-box"><div class="ani-icon">🧬</div><div><div class="ani-title">GTDB-Tk result</div><div class="ani-desc">{verdict}</div></div></div>
  <details class="tool-details" open>
    <summary><span class="det-pill">table</span>GTDB lineage</summary>
    <table class="data-table"><thead><tr><th>Rank</th><th>Assignment</th></tr></thead><tbody>{rank_rows}</tbody></table>
  </details>
  <details class="tool-details">
    <summary><span class="det-pill">table</span>Placement details</summary>
    <table class="data-table"><tbody>{stat_rows}</tbody></table>
    {warn_txt}
  </details>
  <div class="source-note">Source: <code>08_taxonomy/gtdbtk/gtdbtk.bac120.summary.tsv</code></div>
</div>"""

    # ── NanoPlot collapsible ──
    nanoplot_section = ""
    if nanoplot_html:
        nanoplot_section = f"""
<details class="tool-details">
  <summary><span class="det-pill">1b</span>NanoPlot — read length and quality distributions</summary>
  <div class="embed-wrap">{nanoplot_html}</div>
  <div class="source-note">Embedded from: <code>00_preprocessing/nanoplot/NanoPlot-NanoPlot-report.html</code></div>
</details>"""

    # ── QUAST collapsible ──
    quast_section = ""
    if quast_html:
        quast_section = f"""
<details class="tool-details">
  <summary><span class="det-pill">2</span>QUAST — full interactive assembly statistics report</summary>
  <div class="embed-wrap quast-wrap">{quast_html}</div>
  <div class="source-note">Full report embedded from: <code>02_quast/report.html</code></div>
</details>"""

    # ── Bakta genome map collapsible ──
    genome_map_section = ""
    if bakta_svg:
        genome_map_section = f"""
<details class="tool-details" open>
  <summary><span class="det-pill">5a</span>Bakta — circular genome map</summary>
  <div class="genome-map">{bakta_svg}</div>
  <div class="source-note">Source: <code>05_annotation/bakta/polished.svg</code></div>
</details>"""

    # ── MetaCerberus collapsible ──
    mc_section = ""
    if mc_kegg_html or mc_foam_html:
        kegg_block = f"""
<details class="tool-details" open>
  <summary><span class="det-pill">KEGG</span>KEGG functional annotation sunburst</summary>
  {mc_kegg_html}
  <div class="source-note">Source: <code>05_annotation/metacerberus/step_10-visualizeData/Protein_polished/sunburst_KOFam_all_KEGG.html</code></div>
</details>""" if mc_kegg_html else ""

        foam_block = f"""
<details class="tool-details">
  <summary><span class="det-pill">FOAM</span>FOAM functional annotation sunburst</summary>
  {mc_foam_html}
  <div class="source-note">Source: <code>05_annotation/metacerberus/step_10-visualizeData/Protein_polished/sunburst_KOFam_all_FOAM.html</code></div>
</details>""" if mc_foam_html else ""

        mc_section = f"""
<div id="metacerberus" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">5b</span>
    <div>
      <div class="tool-name">MetaCerberus — HMM-based functional annotation</div>
      <div class="tool-desc">Predicted proteins were searched against KOFam (KEGG) and FOAM databases using HMMER (E-value ≤ 1×10⁻¹⁵). HMM profiles detect remote homologs that sequence-similarity tools miss — particularly valuable for novel organisms with few close database relatives.</div>
    </div>
  </div>
  {kegg_block}
  {foam_block}
</div>"""

    # ── MicrobeAnnotator collapsible ──
    # ── MetaCerberus: table-based summary (its own figures need Chrome, which the container lacks) ──
    mc_rollup = data.get("mc_rollup")
    if not mc_section and mc_rollup:
        from html import escape as _hesc

        def _mc_bars(items, n):
            items = sorted(items, key=lambda x: -x[1])[:n]
            top = max([c for _, c in items] or [1])
            out = ""
            for name, c in items:
                pct = 100.0 * c / top
                out += f"<tr><td>{_hesc(name)}</td><td style='width:80px'>{c}</td><td style='width:42%'><div style='height:10px;border-radius:5px;background:#00B4D8;width:{pct:.0f}%'></div></td></tr>"
            return out

        mc_l1 = _mc_bars(mc_rollup[1], 12)
        mc_l2 = _mc_bars(mc_rollup[2], 15)
        mc_l3 = _mc_bars(mc_rollup[3], 25)
        mc_section = f"""
<div id="metacerberus" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">MC</span>
    <div>
      <div class="tool-name">MetaCerberus — KEGG functional categories</div>
      <div class="tool-desc">Proteins were searched against the KOFam HMM database with MetaCerberus. Bars show how many genes fall in each KEGG category; a gene can belong to more than one category. The tool's own interactive plots are not generated in this pipeline, so the counts below are taken directly from its rollup table.</div>
    </div>
  </div>
  <table class="data-table">
    <thead><tr><th>KEGG category (level 1)</th><th>Genes</th><th></th></tr></thead>
    <tbody>{mc_l1}</tbody>
  </table>
  <table class="data-table" style="margin-top:1rem">
    <thead><tr><th>Top subcategories (level 2)</th><th>Genes</th><th></th></tr></thead>
    <tbody>{mc_l2}</tbody>
  </table>
  <details class="tool-details">
    <summary>Top 25 KEGG pathways (level 3)</summary>
    <table class="data-table">
      <thead><tr><th>Pathway</th><th>Genes</th><th></th></tr></thead>
      <tbody>{mc_l3}</tbody>
    </table>
  </details>
  <div class="source-note">Source: <code>05_annotation/metacerberus/step_09-parse/Protein_polished/rollup-counts_KOFam_all_KEGG.tsv</code></div>
</div>"""

    ma_section = ""
    if ma_modules or ma_heatmap_b64:
        # Group by pathway group, mean completeness
        groups = {}
        for row in ma_modules:
            g = row["group"]
            if g not in groups:
                groups[g] = []
            groups[g].append(row["completeness"])
        group_means = {g: round(sum(v)/len(v), 1) for g, v in groups.items()}
        sorted_groups = sorted(group_means.items(), key=lambda x: -x[1])
        ma_labels_js = json.dumps([g for g, _ in sorted_groups])
        ma_values_js = json.dumps([v for _, v in sorted_groups])

        pdf_blocks = ""
        if ma_heatmap_b64:
            pdf_blocks += f"""
<details class="tool-details">
  <summary><span class="det-pill">PDF</span>KEGG module completion heatmap</summary>
  <embed src="data:application/pdf;base64,{ma_heatmap_b64}" type="application/pdf" width="100%" height="500px" style="border-radius:6px">
  <div class="source-note">Source: <code>05_annotation/microbeannotator/metabolic_summary__heatmap.pdf</code></div>
</details>"""
        if ma_barplot_b64:
            pdf_blocks += f"""
<details class="tool-details">
  <summary><span class="det-pill">PDF</span>Metabolism type barplot</summary>
  <embed src="data:application/pdf;base64,{ma_barplot_b64}" type="application/pdf" width="100%" height="380px" style="border-radius:6px">
  <div class="source-note">Source: <code>05_annotation/microbeannotator/metabolic_summary__barplot.pdf</code></div>
</details>"""

        ma_section = f"""
<div id="microbeannotator" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">5c</span>
    <div>
      <div class="tool-name">MicrobeAnnotator — KEGG metabolic pathway reconstruction</div>
      <div class="tool-desc">Proteins were iteratively searched against KOFam and Swissprot using Diamond (light mode). KEGG module completeness shows which metabolic pathways are fully present, partial, or absent. Each bar shows the mean completeness across all modules in that pathway group ({len(ma_modules)} modules assessed total).</div>
    </div>
  </div>
  <details class="tool-details" open>
    <summary><span class="det-pill">chart</span>Pathway group completeness</summary>
    <div id="maChart" style="height:480px"></div>
    <div class="source-note">Source: <code>05_annotation/microbeannotator/metabolic_summary__module_completeness.tab</code></div>
  </details>
  {pdf_blocks}
</div>
<script>
(function(){{
  var maLabels={ma_labels_js};
  var maValues={ma_values_js};
  Plotly.newPlot('maChart',[{{
    x:maValues, y:maLabels, type:'bar', orientation:'h',
    marker:{{
      color:maValues.map(function(v){{
        return v>=80?'#6AB321':v>=50?'#FADD00':v>=20?'#FE8403':'#F42E2A';
      }}),
      opacity:0.88,
    }},
    hovertemplate:'<b>%{{y}}</b><br>Mean completeness: %{{x:.1f}}%<extra></extra>',
    text:maValues.map(function(v){{return v.toFixed(0)+'%';}}),
    textposition:'outside',
    textfont:{{color:'#aaaacc',size:10}},
  }}],{{
    paper_bgcolor:'transparent',plot_bgcolor:'#2a2a3d',
    font:{{family:'Space Grotesk',color:'#aaaacc',size:11}},
    xaxis:{{gridcolor:'#333355',range:[0,115],title:{{text:'Mean module completeness (%)',font:{{color:'#aaaacc'}}}},tickfont:{{color:'#aaaacc'}}}},
    yaxis:{{gridcolor:'#333355',tickfont:{{color:'#e0e0f0',size:10}},automargin:true}},
    margin:{{t:20,r:70,b:50,l:220}},bargap:0.25,
  }},{{responsive:true,displayModeBar:false}});
}})();
</script>"""

    # ── RGI/CARD ──
    rgi_section = ""
    rgi_hits = rgi.get("hits", [])
    if rgi_hits:
        from html import escape as _re
        hi_hits = rgi.get("strict", [])
        lo_hits = [h for h in rgi_hits if h["cutoff"] not in ("Perfect", "Strict")]
        weak = [h for h in lo_hits if h["ident"] is not None and h["ident"] < 80]

        def _tally(field):
            hi, lo = {}, {}
            for h in rgi_hits:
                tgt = hi if h["cutoff"] in ("Perfect", "Strict") else lo
                for v in h[field].split(";"):
                    v = v.strip()
                    if v and v != "n/a":
                        tgt[v] = tgt.get(v, 0) + 1
            keys = sorted(set(hi) | set(lo),
                          key=lambda k: -(hi.get(k, 0) + lo.get(k, 0)))[:15]
            keys.reverse()
            return keys, [hi.get(k, 0) for k in keys], [lo.get(k, 0) for k in keys]

        dk, dhi, dlo = _tally("drug_class")
        mk, mhi, mlo = _tally("mechanism")
        drug_js = hbar_js("rgiDrug", dk, [("Perfect / Strict", dhi, "#6AB321"),
                                          ("Loose", dlo, "#FE8403")], "AMR hits", 260)
        mech_js = hbar_js("rgiMech", mk, [("Perfect / Strict", mhi, "#6AB321"),
                                          ("Loose", mlo, "#FE8403")], "AMR hits", 260)
        drug_h = max(220, 60 + 26 * len(dk))
        mech_h = max(220, 60 + 26 * len(mk))
        hi_rows = ""
        for h in hi_hits:
            hi_rows += ("<tr><td><code>" + _re(h["gene"]) + "</code></td><td>"
                        + _re(h["cutoff"]) + "</td><td>" + _re(h["drug_class"])
                        + "</td><td>" + _re(h["mechanism"]) + "</td><td>"
                        + _re(h["identity"]) + "%</td></tr>")
        if hi_hits:
            hi_table = ("<table class='data-table'><thead><tr><th>Gene</th><th>Cut-off</th>"
                        "<th>Drug class</th><th>Mechanism</th><th>Identity</th></tr></thead>"
                        "<tbody>" + hi_rows + "</tbody></table>")
        else:
            hi_table = "<p class='no-data'>No Perfect or Strict hits detected.</p>"
        lo_sorted = sorted(lo_hits, key=lambda h: -(h["ident"] or 0))[:300]
        lo_rows = ""
        for h in lo_sorted:
            is_weak = h["ident"] is not None and h["ident"] < 80
            style = ' style="color:#FE8403"' if is_weak else ""
            lo_rows += ("<tr><td><code>" + _re(h["gene"]) + "</code></td><td>"
                        + _re(h["drug_class"]) + "</td><td>" + _re(h["mechanism"])
                        + "</td><td" + style + ">" + _re(h["identity"]) + "%"
                        + (" (weak)" if is_weak else "") + "</td></tr>")
        verdict = ("<strong>" + str(len(hi_hits)) + "</strong> Perfect/Strict and <strong>"
                   + str(len(lo_hits)) + "</strong> Loose hits. Perfect and Strict hits are "
                   "high-confidence matches to known resistance genes. Loose hits are "
                   "more distant homologs; <strong>" + str(len(weak)) + "</strong> of them have "
                   "under 80% identity to the CARD reference and are usually "
                   "housekeeping or efflux-pump family members, not acquired resistance. "
                   "Treat Loose hits as candidates to check, not as confirmed resistance.")
        rgi_section = f"""
<div id="rgi" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">AMR</span>
    <div>
      <div class="tool-name">RGI/CARD — Antimicrobial Resistance Gene Detection</div>
      <div class="tool-desc">The Resistance Gene Identifier searched the genome against the Comprehensive Antibiotic Resistance Database (CARD). {verdict}</div>
    </div>
  </div>
  <details class="tool-details" open>
    <summary><span class="det-pill">table</span>Perfect and Strict hits</summary>
    {hi_table}
  </details>
  <details class="tool-details" open>
    <summary><span class="det-pill">chart</span>Hits by drug class</summary>
    <div id="rgiDrug" style="height:{drug_h}px"></div>
  </details>
  <details class="tool-details">
    <summary><span class="det-pill">chart</span>Hits by resistance mechanism</summary>
    <div id="rgiMech" style="height:{mech_h}px"></div>
  </details>
  <details class="tool-details">
    <summary><span class="det-pill">table</span>Loose hits ({len(lo_hits)}; weak matches in orange)</summary>
    <table class="data-table"><thead><tr><th>Gene</th><th>Drug class</th><th>Mechanism</th><th>Identity</th></tr></thead><tbody>{lo_rows}</tbody></table>
  </details>
  {drug_js}{mech_js}
  <div class="source-note">Source: <code>05_annotation/rgi/rgi_results.txt</code> · Database: CARD</div>
</div>"""

    # ── eggNOG ──
    eggnog_section = ""
    if eggnog.get("annotated", 0) > 0:
        cog_cats = {
            "J": "Translation", "A": "RNA processing", "K": "Transcription",
            "L": "Replication/repair", "B": "Chromatin structure", "D": "Cell cycle",
            "Y": "Nuclear structure", "V": "Defense", "T": "Signal transduction",
            "M": "Cell wall/membrane", "N": "Cell motility", "Z": "Cytoskeleton",
            "W": "Extracellular", "U": "Secretion/vesicular", "O": "Chaperones",
            "X": "Mobilome", "C": "Energy production", "G": "Carbohydrate metabolism",
            "E": "Amino acid metabolism", "F": "Nucleotide metabolism",
            "H": "Coenzyme metabolism", "I": "Lipid metabolism",
            "P": "Inorganic ion transport", "Q": "Secondary metabolites",
            "R": "General function", "S": "Unknown function",
        }
        cog_rows = ""
        for cat, count in sorted(eggnog["cog_counts"].items(), key=lambda x: -x[1]):
            desc = cog_cats.get(cat, cat)
            cog_rows += f"<tr><td><code>{cat}</code></td><td>{desc}</td><td>{count}</td></tr>"
        eggnog_section = f"""
<div id="eggnog" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">COG</span>
    <div>
      <div class="tool-name">eggNOG-mapper — Functional Annotation</div>
      <div class="tool-desc">eggNOG-mapper assigned COG categories, KEGG KO numbers, and GO terms to predicted proteins using DIAMOND search against the eggNOG database.
      <strong>{eggnog['annotated']}</strong> proteins annotated · <strong>{eggnog['kegg_count']}</strong> KEGG KO assignments · <strong>{eggnog['go_count']}</strong> GO terms</div>
    </div>
  </div>
  <table class="data-table">
    <thead><tr><th>COG</th><th>Function</th><th>Genes</th></tr></thead>
    <tbody>{cog_rows}</tbody>
  </table>
  <div class="source-note">Source: <code>05_annotation/eggnog/polished.emapper.annotations</code></div>
</div>"""

    # ── InterProScan ──
    ips_section = ""
    if ips.get("unique_proteins", 0) > 0:
        def _lab(acc, desc, n=58):
            t = (acc + "  " + desc).strip()
            return t if len(t) <= n else t[: n - 1] + "…"
        dbs = sorted(ips["db_counts"].items(), key=lambda x: x[1])
        db_js = hbar_js("ipsDb", [d for d, _ in dbs],
                        [("Hits", [c for _, c in dbs], "#4FA3E0")], "Signature hits", 150)
        ti = list(reversed(ips.get("top_interpro", [])))
        ipr_js = hbar_js("ipsIpr", [_lab(a, d) for a, d, _ in ti],
                         [("Proteins", [n for _, _, n in ti], "#9B7BE0")], "Proteins", 340)
        tp = list(reversed(ips.get("top_pfam", [])))
        pf_js = hbar_js("ipsPfam", [_lab(a, d) for a, d, _ in tp],
                        [("Proteins", [n for _, _, n in tp], "#4FD1C5")], "Proteins", 340)
        db_h = max(220, 60 + 30 * len(dbs))
        ipr_h = max(220, 60 + 26 * len(ti))
        pf_h = max(220, 60 + 26 * len(tp))
        ips_section = f"""
<div id="interproscan" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">IPS</span>
    <div>
      <div class="tool-name">InterProScan — Protein Domain Annotation</div>
      <div class="tool-desc">InterProScan searched predicted proteins against Pfam, Gene3D, TIGRFAM, HAMAP, SMART, Coils, ProSitePatterns, and ProSiteProfiles.
      <strong>{ips['unique_proteins']}</strong> proteins matched at least one signature · <strong>{ips['go_count']}</strong> unique GO terms assigned</div>
    </div>
  </div>
  <details class="tool-details" open>
    <summary><span class="det-pill">chart</span>Signature hits per database</summary>
    <div id="ipsDb" style="height:{db_h}px"></div>
  </details>
  <details class="tool-details" open>
    <summary><span class="det-pill">chart</span>Most common InterPro families (proteins)</summary>
    <div id="ipsIpr" style="height:{ipr_h}px"></div>
  </details>
  <details class="tool-details">
    <summary><span class="det-pill">chart</span>Most common Pfam domains (proteins)</summary>
    <div id="ipsPfam" style="height:{pf_h}px"></div>
  </details>
  {db_js}{ipr_js}{pf_js}
  <div class="source-note">Source: <code>05_annotation/interproscan/polished.faa.tsv</code></div>
</div>"""

    # ── OrthoFinder ──
    of_section = ""
    if of and of.get("per"):
        from html import escape as _hesc
        per = of["per"]
        ov = of["overall"]
        genes = of["genes"]
        n_genes = per.get("Number of genes", "-")
        pct_assigned = per.get("Percentage of genes in orthogroups", "-")
        n_unassigned = per.get("Number of unassigned genes", "-")
        n_specific = per.get("Number of genes in species-specific orthogroups", "-")
        try:
            n_refs = int(float(ov.get("Number of species", "0"))) - 1
        except ValueError:
            n_refs = 0
        n_hypo = sum(1 for g in genes if g["hypo"] is True)
        n_annot = sum(1 for g in genes if g["hypo"] is False)
        if n_annot + n_hypo == 0:
            annot_txt = "."
        else:
            annot_txt = f": <strong>{n_annot}</strong> carry a functional annotation and <strong>{n_hypo}</strong> are hypothetical."
        gene_rows = ""
        for g in sorted(genes, key=lambda x: ({False: 0, True: 1, None: 2}[x["hypo"]], x["gene"])):
            status = "hypothetical" if g["hypo"] else ("annotated" if g["hypo"] is False else "not matched to Bakta")
            gene_rows += f"<tr><td>{_hesc(g['gene'])}</td><td>{_hesc(g['contig'])}</td><td>{_hesc(g['product'])}</td><td>{status}</td><td>{_hesc(g['kind'])}</td></tr>"
        of_tree_html = ""
        sp_tree = data.get("species_tree")
        if sp_tree:
            sp_tree_escaped = sp_tree.replace("\\", "\\\\").replace("`", "\\`")
            of_tree_html = f"""
  <div class="tool-desc" style="margin-top:1rem"><strong>Species tree.</strong> Inferred by OrthoFinder from all orthogroups shared across the {n_refs + 1} genomes. With so few genomes the topology and especially the root are tentative; node labels are support values from 0 to 1 and branch lengths are substitutions per site. Reference genomes are labelled by organism and accession. Use this to see which reference the isolate sits closest to, not to assign it a taxonomy.</div>
  <div id="phylocanvas-species-tree" style="width:100%;height:300px;border-radius:8px;overflow:hidden;background:#1a1a2e;margin-bottom:1rem"></div>
  <script>
  (function() {{
    function initSpTree() {{
      if (typeof phylocanvas === 'undefined') {{
        setTimeout(initSpTree, 100);
        return;
      }}
      var container = document.getElementById('phylocanvas-species-tree');
      var tree = new phylocanvas.PhylocanvasGL(container, {{
        size: {{ width: container.offsetWidth || 800, height: 300 }},
        source: `{sp_tree_escaped}`,
        type: phylocanvas.TreeTypes.Rectangular,
        showLabels: true,
        showLeafLabels: true,
        nodeSize: 8,
        fontSize: 13,
        fontFamily: 'Space Grotesk, sans-serif',
        padding: 24,
        colour: [224, 224, 240, 255],
        strokeColour: [250, 221, 0, 200],
        fillColour: [250, 221, 0, 255],
        highlightColour: [254, 132, 3, 255],
        backgroundColour: [26, 26, 46, 255],
        branchColour: [160, 160, 200, 220],
      }});
      window.addEventListener('resize', function() {{
        tree.resize(container.offsetWidth, 300);
      }});
    }}
    initSpTree();
  }})();
  </script>"""
        of_section = f"""
<div id="orthofinder" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">7</span>
    <div>
      <div class="tool-name">OrthoFinder — novel gene candidates</div>
      <div class="tool-desc">The isolate's proteins (from Bakta) were compared with {n_refs} RefSeq genomes chosen as the closest by Mash distance. <strong>{pct_assigned}%</strong> of the isolate's {n_genes} genes belong to orthogroups shared with at least one reference. <strong>{n_unassigned}</strong> genes are unassigned and <strong>{n_specific}</strong> more sit in isolate-only orthogroups, giving <strong>{len(genes)}</strong> genes with no homolog in the references{annot_txt} These are candidates, not proof of novelty. At this evolutionary distance many reflect ordinary divergence, and short gene fragments from residual sequencing errors can also fail to match.</div>
    </div>
  </div>
  {of_tree_html}
  <details class="tool-details">
    <summary>All {len(genes)} genes without a homolog in the references</summary>
    <table class="data-table">
      <thead><tr><th>Gene</th><th>Contig</th><th>Bakta product</th><th>Status</th><th>OrthoFinder</th></tr></thead>
      <tbody>{gene_rows}</tbody>
    </table>
  </details>
  <div class="source-note">Source: <code>07_novel_genes/orthofinder/</code> · annotations from <code>05_annotation/bakta/polished.tsv</code></div>
</div>"""

    # ── Tree ──
    tree_section = ""
    if tree_nwk:
        # Build label map from vsearch hits: locus_tag -> locus_tag (identity%)
        vsearch_map = {}
        for hit in vsearch:
            tag = hit['query'].split()[0]
            vsearch_map[tag] = f"{tag} ({hit['identity']}%)"
        # Replace locus tags in newick string with labelled versions
        tree_nwk_labelled = tree_nwk.strip()
        for tag, label in vsearch_map.items():
            tree_nwk_labelled = tree_nwk_labelled.replace(tag, label.replace(' ', '_'))
        tree_nwk_escaped = tree_nwk_labelled.replace("\\", "\\\\").replace("`", "\\`")
        tree_section = f"""
<div id="tree" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">8c</span>
    <div>
      <div class="tool-name">FastTree2 — Maximum likelihood phylogenetic tree</div>
      <div class="tool-desc">16S rRNA sequences extracted by Bakta were aligned using MUSCLE 5 (PPP algorithm) and a maximum likelihood phylogenetic tree was inferred using FastTree2 (GTR+Gamma model with SH-like support values). The tree shows evolutionary relationships between the {len(vsearch)} 16S rRNA copies identified in this isolate. Use the controls to zoom, pan, and switch between rectangular and radial layouts.</div>
    </div>
  </div>
  <div id="phylocanvas-tree" style="width:100%;height:420px;border-radius:8px;overflow:hidden;background:#1a1a2e"></div>
  <script>
  (function() {{
    function initTree() {{
      if (typeof phylocanvas === 'undefined') {{
        setTimeout(initTree, 100);
        return;
      }}
      var container = document.getElementById('phylocanvas-tree');
      var tree = new phylocanvas.PhylocanvasGL(container, {{
        size: {{ width: container.offsetWidth || 800, height: 420 }},
        source: `{tree_nwk_escaped}`,
        type: phylocanvas.TreeTypes.Rectangular,
        showLabels: true,
        showLeafLabels: true,
        nodeSize: 8,
        fontSize: 13,
        fontFamily: 'Space Grotesk, sans-serif',
        padding: 24,
        colour: [224, 224, 240, 255],
        strokeColour: [250, 221, 0, 200],
        fillColour: [250, 221, 0, 255],
        highlightColour: [254, 132, 3, 255],
        backgroundColour: [26, 26, 46, 255],
        branchColour: [160, 160, 200, 220],
      }});
      window.addEventListener('resize', function() {{
        tree.resize(container.offsetWidth, 420);
      }});
    }}
    initTree();
  }})();
  </script>
  <div class="source-note">Full tree: <code>08_taxonomy/phylogeny/tree.nwk</code> · Rendered using Phylocanvas.gl</div>
</div>"""

    # ── Coverage chart JS data ──
    cov_js = json.dumps([
        {"name": c["name"], "coverage": c["coverage"], "length": c["length"]}
        for c in sorted(contigs, key=lambda x: -x["length"])
    ]) if contigs else "[]"

    # ── BUSCO JS data ──
    busco_js = json.dumps({
        "complete":   busco.get("complete", 0),
        "fragmented": busco.get("fragmented", 0),
        "missing":    busco.get("missing", 0),
    })

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>PRISM · {sample}</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Space+Grotesk:wght@300;400;500;600;700&display=swap" rel="stylesheet">
<script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
<script src="https://unpkg.com/@phylocanvas/phylocanvas.gl@latest/dist/bundle.min.js"></script>
<style>
*,*::before,*::after{{box-sizing:border-box;margin:0;padding:0}}
:root{{
  --bg:#1e1e2e;--bg2:#232333;--bg3:#2a2a3d;--bg4:#16162a;
  --text:#e0e0f0;--text2:#aaaacc;--border:#333355;
  --health:{health_col};
}}
body{{font-family:'Space Grotesk',sans-serif;background:var(--bg);color:var(--text);font-size:15px;line-height:1.65}}

/* ── Layout ── */
.wrap{{display:flex;min-height:100vh}}
.sidebar{{width:220px;min-width:220px;background:var(--bg4);border-right:1px solid var(--border);position:sticky;top:0;height:100vh;overflow-y:auto;padding:1.2rem 0;flex-shrink:0}}
.main{{flex:1;padding:2rem 2.5rem;min-width:0;overflow-x:hidden}}

/* ── Sidebar ── */
.sb-logo{{padding:0 1.2rem 1.2rem;border-bottom:1px solid var(--border);margin-bottom:0.8rem}}
.sb-prism{{font-size:1.5rem;font-weight:700;letter-spacing:0.06em;
  background:linear-gradient(120deg,#FADD00,#FE8403,#F42E2A,#6AB321,#0750D4,#3E2B7F);
  -webkit-background-clip:text;-webkit-text-fill-color:transparent;background-clip:text}}
.sb-sample{{font-size:0.78rem;color:var(--text2);margin-top:3px;word-break:break-all}}
.sb-section{{padding:0.2rem 0}}
.sb-label{{font-size:0.6rem;font-weight:600;letter-spacing:0.1em;text-transform:uppercase;color:var(--text2);padding:0.5rem 1.2rem 0.2rem}}
.sb-link{{display:flex;align-items:center;gap:8px;padding:0.38rem 1.2rem;font-size:0.82rem;color:var(--text2);text-decoration:none;border-left:3px solid transparent;transition:all 0.15s}}
.sb-link:hover,.sb-link.active{{color:var(--text);background:var(--bg3);border-left-color:var(--health)}}
.sb-dot{{width:6px;height:6px;border-radius:50%;background:var(--border);flex-shrink:0;transition:background 0.15s}}
.sb-link.active .sb-dot{{background:var(--health)}}

/* ── Health popup ── */
.health-popup{{position:fixed;top:1.2rem;left:50%;transform:translateX(-50%);
  background:var(--bg3);border:2px solid {health_col};border-radius:12px;
  padding:1rem 2rem 1rem 1.2rem;max-width:540px;width:calc(100% - 2rem);
  z-index:999;box-shadow:0 8px 40px #00000077,0 0 20px {health_col}22;
  animation:slideIn 0.35s cubic-bezier(0.34,1.4,0.64,1);transition:opacity 0.4s}}
@keyframes slideIn{{from{{opacity:0;transform:translateX(-50%) translateY(-20px)}}to{{opacity:1;transform:translateX(-50%) translateY(0)}}}}
.hp-row{{display:flex;align-items:flex-start;gap:10px}}
.hp-dot{{width:10px;height:10px;border-radius:50%;background:{health_col};box-shadow:0 0 8px {health_col};flex-shrink:0;margin-top:4px}}
.hp-title{{font-weight:700;font-size:0.98rem;color:{health_col};margin-bottom:3px}}
.hp-text{{font-size:0.84rem;color:var(--text2);line-height:1.5}}
.hp-close{{position:absolute;top:0.6rem;right:0.9rem;background:none;border:none;color:var(--text2);font-size:1.4rem;cursor:pointer;line-height:1}}
.hp-close:hover{{color:var(--text)}}

/* ── Page header ── */
.page-header{{margin-bottom:2rem;padding-bottom:1.5rem;border-bottom:1px solid var(--border)}}
.page-title{{font-size:2.1rem;font-weight:700;color:{health_col};margin-bottom:4px}}
.page-sub{{font-size:0.95rem;color:var(--text2)}}
.page-meta{{font-size:0.78rem;color:var(--text2);margin-top:6px;opacity:0.6}}

/* ── Stat cards — 8 across, rainbow ── */
.stat-row{{display:grid;grid-template-columns:repeat(8,1fr);gap:9px;margin:1rem 0 1.5rem}}
.stat-card{{border-radius:9px;padding:14px 8px;text-align:center;border:1.5px solid}}
.stat-val{{font-size:1.35rem;font-weight:700;display:block;margin-bottom:3px;line-height:1.2}}
.stat-lab{{font-size:0.63rem;color:var(--text2);text-transform:uppercase;letter-spacing:0.06em;display:block}}

/* ── Section titles ── */
.section-title{{display:flex;align-items:center;gap:10px;margin:2.5rem 0 0.5rem}}
.sec-pill{{
  padding:2px 10px;border-radius:20px;
  background:var(--bg3);border:1px solid var(--border);
  font-size:0.75rem;font-weight:700;color:var(--text2);
  flex-shrink:0;
}}
.sec-name{{font-size:1.15rem;font-weight:600;color:var(--text)}}
.sec-desc{{font-size:0.85rem;color:var(--text2);margin-bottom:1.2rem;line-height:1.6;max-width:860px}}

/* ── Tool blocks ── */
.tool-block{{background:var(--bg3);border-radius:10px;border:1px solid var(--border);padding:18px 22px;margin-bottom:1rem}}
.tool-header{{display:flex;align-items:flex-start;gap:12px;margin-bottom:1rem}}
.tool-pill{{
  padding:2px 9px;border-radius:20px;
  background:var(--bg2);border:1px solid var(--border);
  font-size:0.7rem;font-weight:700;color:var(--text2);
  flex-shrink:0;margin-top:2px;white-space:nowrap;
}}
.tool-name{{font-size:1rem;font-weight:600;color:var(--text);margin-bottom:3px}}
.tool-desc{{font-size:0.83rem;color:var(--text2);line-height:1.55}}

/* ── Tables — NO zebra ── */
table{{width:100%;border-collapse:collapse;font-size:14px}}
thead th{{
  background:var(--bg4);color:var(--text);
  padding:10px 14px;font-weight:600;
  border-bottom:2px solid var(--border);text-align:left;font-size:13px;
}}
tbody tr{{border-bottom:1px solid var(--border);background:transparent!important}}
tbody tr:hover{{background:var(--bg2)}}
tbody td{{padding:10px 14px;color:var(--text2)}}
.td-name{{color:var(--text);font-weight:500;font-family:monospace;font-size:13px}}
.td-num{{text-align:right;font-variant-numeric:tabular-nums;color:var(--text)}}

/* ── Badges ── */
.badge{{display:inline-block;padding:2px 8px;border-radius:20px;font-size:10px;font-weight:600}}
.badge-circ{{background:#2E1F60;color:#c8b8ff}}
.badge-lin{{background:var(--bg2);color:var(--text2);border:1px solid var(--border)}}
.badge-rpt{{background:#3d1010;color:#ffaaaa}}
.badge-high{{background:#3d2800;color:#ffcc77;margin-left:4px}}
.badge-low{{background:#3d0a0a;color:#ff9999;margin-left:4px}}

/* ── Details/collapsible ── */
details.tool-details{{background:var(--bg2);border-radius:8px;padding:12px 16px;margin-bottom:0.8rem;border:1px solid var(--border)}}
details.tool-details summary{{cursor:pointer;font-weight:600;font-size:0.88rem;color:var(--text2);list-style:none;display:flex;align-items:center;gap:8px}}
details.tool-details summary::-webkit-details-marker{{display:none}}
details.tool-details summary::before{{content:"▶";font-size:9px;color:var(--text2);transition:transform 0.18s;flex-shrink:0}}
details.tool-details[open] summary::before{{transform:rotate(90deg)}}
details.tool-details summary:hover{{color:var(--text)}}
details.tool-details[open] summary{{margin-bottom:10px;color:var(--text)}}
.det-pill{{padding:1px 7px;border-radius:20px;background:var(--bg3);border:1px solid var(--border);font-size:0.65rem;font-weight:700;color:var(--text2);flex-shrink:0}}

/* ── NanoQ ── */
.nanoq-grid{{display:grid;grid-template-columns:repeat(6,1fr);gap:8px;margin:0.5rem 0 1rem}}
.nq-card{{border-radius:8px;padding:12px 10px;text-align:center;border:1px solid}}
.nq-val{{font-size:1.15rem;font-weight:700;display:block;margin-bottom:2px}}
.nq-lab{{font-size:0.63rem;color:var(--text2);text-transform:uppercase;letter-spacing:0.06em}}

/* ── Taxonomy breadcrumb ── */
.breadcrumb{{display:flex;flex-wrap:wrap;align-items:center;gap:4px;margin:0.8rem 0}}
.bc-item{{background:var(--bg2);border:1px solid var(--border);border-radius:8px;padding:6px 12px}}
.bc-label{{font-size:0.6rem;color:var(--text2);text-transform:uppercase;letter-spacing:0.08em}}
.bc-val{{font-size:0.9rem;font-weight:600;color:var(--text)}}
.bc-sep{{color:var(--text2);font-size:1.1rem;opacity:0.5}}

/* ── ANI ── */
.ani-box{{display:flex;align-items:flex-start;gap:16px;background:var(--bg2);border-radius:10px;padding:16px 20px;margin:0.8rem 0;border-left:4px solid var(--border)}}
.ani-novel{{border-left-color:#FADD00}}
.ani-same{{border-left-color:#6AB321}}
.ani-diff{{border-left-color:#FE8403}}
.ani-icon{{font-size:1.8rem;flex-shrink:0}}
.ani-val-big{{font-size:2rem;font-weight:700;color:var(--text);flex-shrink:0;min-width:90px}}
.ani-title{{font-weight:600;color:var(--text);margin-bottom:4px}}
.ani-desc{{font-size:0.85rem;color:var(--text2);line-height:1.55}}

/* ── Genome map ── */
.genome-map{{display:flex;justify-content:center;margin:0.5rem 0;overflow:auto}}
.genome-map svg{{max-width:100%;height:auto;max-height:750px}}

/* ── QC grid ── */
.qc-grid{{display:grid;grid-template-columns:1fr 1fr;gap:1rem;margin:0.5rem 0}}
.qc-card{{background:var(--bg2);border-radius:10px;padding:18px;border:1px solid var(--border)}}
.qc-card-title{{font-size:0.75rem;font-weight:600;text-transform:uppercase;letter-spacing:0.08em;color:var(--text2);margin-bottom:1rem}}
.qc-metric{{margin-bottom:14px}}
.qc-label{{font-size:0.78rem;color:var(--text2);margin-bottom:4px}}
.qc-val{{font-size:1.9rem;font-weight:700;line-height:1}}
.qc-bar{{height:5px;border-radius:3px;background:var(--border);margin-top:6px;overflow:hidden}}
.qc-bar-fill{{height:100%;border-radius:3px}}

/* ── Hyp bar ── */
.hyp-bar{{display:flex;height:28px;border-radius:6px;overflow:hidden;gap:2px;margin:1rem 0 0.3rem}}
.hyp-ann{{display:flex;align-items:center;justify-content:center;font-size:11px;font-weight:600;color:white;background:#0750D4}}
.hyp-unk{{display:flex;align-items:center;justify-content:center;font-size:11px;color:var(--text2);background:var(--bg2);border:1px solid var(--border)}}

/* ── Embed ── */
.embed-wrap{{background:white;border-radius:8px;overflow:hidden;margin:0.8rem 0;min-height:300px}}
.quast-wrap{{min-height:580px}}

/* ── Source note ── */
.source-note{{font-size:11px;color:var(--text2);margin-top:8px;opacity:0.65}}
.source-note code{{background:var(--bg4);padding:1px 5px;border-radius:3px;font-size:11px}}

/* ── Responsive ── */
@media(max-width:1000px){{
  .stat-row{{grid-template-columns:repeat(4,1fr)}}
  .nanoq-grid{{grid-template-columns:repeat(3,1fr)}}
  .qc-grid{{grid-template-columns:1fr}}
}}
@media(max-width:700px){{
  .sidebar{{display:none}}
  .stat-row{{grid-template-columns:repeat(2,1fr)}}
}}
{COLLAPSE_CSS}
</style>
</head>
<body>

<!-- Health popup -->
<div class="health-popup" id="hPopup">
  <button class="hp-close" onclick="fadePopup()">×</button>
  <div class="hp-row">
    <div class="hp-dot"></div>
    <div>
      <div class="hp-title">{health_headline}</div>
      <div class="hp-text">{health_subtext}</div>
    </div>
  </div>
</div>

<div class="wrap">

<!-- Sidebar -->
<nav class="sidebar">
  <div class="sb-logo">
    <div class="sb-prism">PRISM</div>
    <div class="sb-sample">{sample}</div>
  </div>
  <div class="sb-section">
    <div class="sb-label">Sequencing</div>
    <a href="#reads" class="sb-link"><div class="sb-dot"></div>Read QC</a>
  </div>
  <div class="sb-section">
    <div class="sb-label">Assembly</div>
    <a href="#assembly" class="sb-link"><div class="sb-dot"></div>Assembly overview</a>
    <a href="#coverage" class="sb-link"><div class="sb-dot"></div>Coverage per contig</a>
    <a href="#contigs" class="sb-link"><div class="sb-dot"></div>Contig table</a>
    <a href="#quast" class="sb-link"><div class="sb-dot"></div>QUAST report</a>
  </div>
  <div class="sb-section">
    <div class="sb-label">Annotation</div>
    <a href="#genome-map" class="sb-link"><div class="sb-dot"></div>Genome map</a>
    <a href="#bakta" class="sb-link"><div class="sb-dot"></div>Bakta summary</a>
    <a href="#metacerberus" class="sb-link"><div class="sb-dot"></div>MetaCerberus</a>
    <a href="#microbeannotator" class="sb-link"><div class="sb-dot"></div>MicrobeAnnotator</a>
  </div>
  <div class="sb-section">
    <div class="sb-label">Quality</div>
    <a href="#qc" class="sb-link"><div class="sb-dot"></div>CheckM2 + BUSCO</a>
  </div>
  <div class="sb-section">
    <div class="sb-label">Novel genes</div>
    <a href="#orthofinder" class="sb-link"><div class="sb-dot"></div>OrthoFinder</a>
  </div>
  <div class="sb-section">
    <div class="sb-label">Taxonomy</div>
    <a href="#taxonomy" class="sb-link"><div class="sb-dot"></div>16S lineage</a>
    <a href="#ani" class="sb-link"><div class="sb-dot"></div>FastANI</a>
    {gtdb_link}
    <a href="#tree" class="sb-link"><div class="sb-dot"></div>Phylogeny</a>
  </div>
</nav>

<!-- Main -->
<main class="main">
<div id="collapseBar" class="collapse-bar"></div>

<div class="page-header">
  <div class="page-title">{sample}</div>
  <div class="page-sub">{genus} · {species} · {tax_identity}% 16S identity to top SILVA hit</div>
  <div class="page-meta">PRISM v1.0 · {now}</div>
</div>

<!-- READS -->
<div id="reads">
  <div class="section-title"><div class="sec-pill">0</div><div class="sec-name">Sequencing</div></div>
  <div class="sec-desc">{seq_desc}</div>
  {nanoq_html}
  {filt_html}
  {nanoplot_section}
</div>

<!-- ASSEMBLY -->
<div id="assembly">
  <div class="section-title"><div class="sec-pill">1</div><div class="sec-name">Assembly</div></div>
  <div class="sec-desc">Raw reads were assembled de novo using Flye 2.9.6 (--nano-hq mode). The draft assembly was then polished using Medaka 2.2.2 with the chemistry-matched neural network model (R9.4.1 SUP), which corrects systematic basecalling errors using the original raw reads.</div>
  <div class="stat-row">
    {stat_cards_html}
  </div>
</div>

<div id="coverage" class="tool-block">
  <div class="tool-header">
    <span class="tool-pill">1a</span>
    <div>
      <div class="tool-name">Coverage per contig</div>
      <div class="tool-desc">Mean sequencing depth for each assembled contig. The dashed line marks the overall mean ({mean_cov:.1f}×). Contigs more than 1.5× above the mean (orange) may represent plasmids or repeat elements. Contigs below half the mean (red) may be assembly artefacts.</div>
    </div>
  </div>
  <div id="covChart" style="height:300px"></div>
</div>

<div id="contigs">
  <details class="tool-details">
    <summary><span class="det-pill">1b</span>Contig table — {n_contigs} sequences</summary>
    <table>
      <thead><tr><th>Contig</th><th>Length</th><th>Coverage</th><th>Topology</th><th>Flag</th></tr></thead>
      <tbody>{contig_rows}</tbody>
    </table>
    <div class="source-note">Source: <code>01_assembly/flye/assembly_info.txt</code></div>
  </details>
</div>

<div id="quast">
  {quast_section}
</div>

<!-- ANNOTATION -->
<div id="genome-map">
  <div class="section-title"><div class="sec-pill">5</div><div class="sec-name">Annotation</div></div>
  <div class="sec-desc">The polished genome was annotated using Bakta 1.12.0 (full database v6.0). Bakta performs a tiered annotation search against UniProt, NCBI non-redundant, RFAM, and ISfinder databases. Functional depth was further extended using MetaCerberus (HMM-based) and MicrobeAnnotator (metabolic pathway reconstruction).</div>
  <details class="tool-details" open>
    <summary><span class="det-pill">5a</span>Bakta — annotation overview</summary>
    <div style="font-size:0.83rem;color:var(--text2);margin-bottom:1rem;line-height:1.55">Summary of annotated features. Hypothetical proteins may represent novel gene families unique to this organism.</div>
    <table>
      <thead><tr><th>Feature</th><th>Count</th></tr></thead>
      <tbody>
        <tr><td>Protein-coding genes (CDSs)</td><td class="td-num">{bakta.get('CDSs','—')}</td></tr>
        <tr><td>Hypothetical proteins</td><td class="td-num">{bakta.get('hypotheticals','—')}</td></tr>
        <tr><td>Pseudogenes</td><td class="td-num">{bakta.get('pseudogenes','—')}</td></tr>
        <tr><td>tRNAs</td><td class="td-num">{bakta.get('tRNAs','—')}</td></tr>
        <tr><td>rRNAs</td><td class="td-num">{bakta.get('rRNAs','—')}</td></tr>
        <tr><td>ncRNAs</td><td class="td-num">{bakta.get('ncRNAs','—')}</td></tr>
        <tr><td>CRISPR arrays</td><td class="td-num">{bakta.get('CRISPR arrays','—')}</td></tr>
        <tr><td>Coding density</td><td class="td-num">{bakta.get('coding density','—')}%</td></tr>
      </tbody>
    </table>
    <div style="margin-top:1.2rem">
      <div style="font-size:0.75rem;color:var(--text2);margin-bottom:6px;text-transform:uppercase;letter-spacing:0.06em">Functional annotation coverage</div>
      <div class="hyp-bar">
        <div class="hyp-ann" style="width:{100-hyp_pct}%">{100-hyp_pct:.1f}% annotated</div>
        <div class="hyp-unk" style="width:{hyp_pct}%">{hyp_pct}% hypothetical</div>
      </div>
    </div>
    <div class="source-note">Source: <code>05_annotation/bakta/polished.txt</code> · Full annotation: <code>05_annotation/bakta/polished.tsv</code> · Hypotheticals: <code>05_annotation/bakta/polished.hypotheticals.tsv</code></div>
  </details>
  {genome_map_section}
</div>

{mc_section}

{ma_section}

<!-- QUALITY ASSESSMENT -->
<div id="qc">
  <div class="section-title"><div class="sec-pill">6</div><div class="sec-name">Quality Assessment</div></div>
  <div class="sec-desc">Genome quality was evaluated using two complementary methods. CheckM2 uses a machine learning model trained on protein markers to estimate genome completeness and contamination — this approach is more accurate than marker-gene databases for novel organisms. BUSCO searches for lineage-specific single-copy orthologs that are expected to be present in every genome from that lineage.</div>
  <div class="qc-grid">
    <div class="qc-card">
      <div class="qc-card-title">CheckM2 v1.1.0</div>
      <div class="qc-metric">
        <div class="qc-label">Completeness — fraction of expected single-copy marker genes present</div>
        <div class="qc-val" style="color:{('#6AB321' if float(completeness or 0)>=90 else '#FE8403' if float(completeness or 0)>=70 else '#F42E2A')}">{completeness}%</div>
        <div class="qc-bar"><div class="qc-bar-fill" style="width:{completeness or 0}%;background:{('#6AB321' if float(completeness or 0)>=90 else '#FE8403' if float(completeness or 0)>=70 else '#F42E2A')}"></div></div>
      </div>
      <div class="qc-metric">
        <div class="qc-label">Contamination — duplicated marker genes suggesting mixed culture (threshold: &lt;5%)</div>
        <div class="qc-val" style="color:{('#6AB321' if float(contamination or 0)<5 else '#FE8403' if float(contamination or 0)<10 else '#F42E2A')}">{contamination}%</div>
        <div class="qc-bar"><div class="qc-bar-fill" style="width:{min(float(contamination or 0)*5,100)}%;background:{('#6AB321' if float(contamination or 0)<5 else '#FE8403' if float(contamination or 0)<10 else '#F42E2A')}"></div></div>
      </div>
      <div style="font-size:12px;color:var(--text2)">
        Model: {checkm2.get('Completeness_Model_Used','—')}<br>
        Translation table: {checkm2.get('Translation_Table_Used','—')}<br>
        Coding density: {checkm2.get('Coding_Density','—')}
      </div>
      <div class="source-note">Source: <code>06_qc/checkm2/quality_report.tsv</code></div>
    </div>
    <div class="qc-card">
      <div class="qc-card-title">BUSCO v5.8.3 · bacteria_odb10 (124 marker genes)</div>
      <div id="buscoChart" style="height:220px"></div>
      <div style="font-size:12px;color:var(--text2);text-align:center;margin-top:0.5rem">
        Complete: {busco.get('complete',0):.1f}% · Fragmented: {busco.get('fragmented',0):.1f}% · Missing: {busco.get('missing',0):.1f}%
      </div>
      <div class="source-note">Source: <code>06_qc/busco/short_summary.specific.bacteria_odb10.busco.txt</code></div>
    </div>
  </div>
</div>

<!-- TAXONOMY -->
<div id="taxonomy">
  <div class="section-title"><div class="sec-pill">8</div><div class="sec-name">Taxonomy</div></div>
  <div class="sec-desc">Taxonomic identity was established through two complementary approaches: 16S rRNA gene sequencing and whole-genome Average Nucleotide Identity (ANI). 16S rRNA sequences were extracted from the Bakta annotation and searched against SILVA 138.1 SSU NR99 (~510,000 sequences) using vsearch. The top hit taxonomy was used to retrieve reference genomes from NCBI for ANI comparison.</div>
  <div class="tool-block">
    <div class="tool-header">
      <span class="tool-pill">8a</span>
      <div>
        <div class="tool-name">16S rRNA taxonomy — vsearch vs SILVA 138.1</div>
        <div class="tool-desc">{len(vsearch)} 16S sequence(s) matched the SILVA database. The top hit identity was {tax_identity}%. Identity ≥95% is considered reliable for genus-level assignment; ≥97% for species-level.</div>
      </div>
    </div>
    {bc_html}
    <div class="source-note">Source: <code>08_taxonomy/vsearch/taxonomy_hit.tsv</code></div>
  </div>
  <div id="ani" class="tool-block">
    <div class="tool-header">
      <span class="tool-pill">8b</span>
      <div>
        <div class="tool-name">FastANI — whole-genome average nucleotide identity</div>
        <div class="tool-desc">ANI is the gold standard for bacterial species delineation. Genomes with ANI ≥95% are considered the same species; ≥70% the same genus. Reference genomes for <em>{ref_taxon}</em> (the lowest taxonomic rank with complete RefSeq genomes available) were downloaded from NCBI RefSeq.</div>
      </div>
    </div>
    {ani_html}
    <div class="source-note">Source: <code>08_taxonomy/fastani/ani_results.tsv</code></div>
  </div>
  {gtdb_section}
  {rgi_section}
  {eggnog_section}
  {ips_section}
  {of_section}
  {tree_section}
</div>

<div style="margin-top:3rem;padding-top:1.5rem;border-top:1px solid var(--border);font-size:11px;color:var(--text2);text-align:center;opacity:0.5">
  PRISM v1.0 · Pipeline for Rapid Isolate Sequencing and Microbial characterisation ·
  <a href="https://github.com/rameenjafri16/epic-genomics-pipeline" style="color:var(--text2)">github.com/rameenjafri16/epic-genomics-pipeline</a>
</div>
</main>
</div>

<script>
function fadePopup(){{
  var el=document.getElementById('hPopup');
  el.style.opacity='0';
  setTimeout(function(){{el.style.display='none'}},400);
}}
setTimeout(fadePopup,9000);

// Coverage chart
(function(){{
  var covData={cov_js};
  var meanCov={mean_cov:.2f};
  if(!covData.length) return;
  Plotly.newPlot('covChart',[
    {{
      x:covData.map(function(d){{return d.name}}),
      y:covData.map(function(d){{return d.coverage}}),
      type:'bar',
      customdata:covData.map(function(d){{return d.length}}),
      hovertemplate:'<b>%{{x}}</b><br>Coverage: %{{y:.1f}}×<br>Length: %{{customdata:,}} bp<extra></extra>',
      marker:{{
        color:covData.map(function(d){{
          return d.coverage>meanCov*1.5?'#FE8403':d.coverage<meanCov*0.5?'#F42E2A':'#6AB321';
        }}),
        opacity:0.85,
      }},
    }},
    {{
      x:covData.map(function(d){{return d.name}}),
      y:covData.map(function(){{return meanCov}}),
      type:'scatter',mode:'lines',
      line:{{color:'#666688',dash:'dash',width:1.5}},
      hoverinfo:'skip',
    }}
  ],{{
    paper_bgcolor:'transparent',plot_bgcolor:'#2a2a3d',
    font:{{family:'Space Grotesk',color:'#aaaacc',size:11}},
    xaxis:{{gridcolor:'#333355',tickfont:{{color:'#e0e0f0',size:10}},title:{{text:'Contig',font:{{color:'#aaaacc'}}}}}},
    yaxis:{{gridcolor:'#333355',title:{{text:'Coverage (×)',font:{{color:'#aaaacc'}}}}}},
    showlegend:false,margin:{{t:20,r:20,b:60,l:60}},bargap:0.25,
  }},{{responsive:true,displayModeBar:false}});
}})();

// BUSCO donut
(function(){{
  var d={busco_js};
  if(d.complete===undefined) return;
  Plotly.newPlot('buscoChart',[{{
    values:[d.complete,d.fragmented,d.missing],
    labels:['Complete','Fragmented','Missing'],
    type:'pie',hole:0.58,
    marker:{{colors:['#0750D4','#FE8403','#555577']}},
    textinfo:'percent',textfont:{{color:'white',size:11}},
    hovertemplate:'<b>%{{label}}</b>: %{{value:.1f}}%<extra></extra>',
  }}],{{
    paper_bgcolor:'transparent',
    font:{{family:'Space Grotesk',color:'#aaaacc',size:10}},
    showlegend:true,
    legend:{{orientation:'h',x:0.5,xanchor:'center',y:-0.1,font:{{color:'#aaaacc',size:10}}}},
    margin:{{t:10,r:10,b:40,l:10}},
    annotations:[{{
      text:d.complete.toFixed(0)+'%',x:0.5,y:0.5,
      xanchor:'center',yanchor:'middle',showarrow:false,
      font:{{size:22,color:'#e0e0f0',family:'Space Grotesk'}},
    }}],
  }},{{responsive:true,displayModeBar:false}});
}})();

// Sidebar scroll highlighting
(function(){{
  var links=document.querySelectorAll('.sb-link');
  var sections=document.querySelectorAll('[id]');
  window.addEventListener('scroll',function(){{
    var cur='';
    sections.forEach(function(s){{
      if(window.scrollY>=s.offsetTop-140) cur=s.id;
    }});
    links.forEach(function(l){{
      l.classList.toggle('active',l.getAttribute('href')==='#'+cur);
    }});
  }}, {{passive:true}});
}})();
</script>
{COLLAPSE_JS}
</body>
</html>"""

    return html


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample",   default=os.path.basename(os.getcwd()))
    parser.add_argument("--runs_dir", default=".")
    parser.add_argument("--output",   default="html/report.html")
    args = parser.parse_args()

    # New structure: called from inside isolate dir, outputs in prism_outputs/
    base = args.runs_dir
    sample = args.sample or os.path.basename(os.getcwd())
    args.sample = sample
    print(f"[PRISM] Generating report for {sample}...")

    busco_path = find_first([
        "prism_outputs/06_qc/busco/short_summary.specific.bacteria_odb10.busco.txt",
        "prism_outputs/06_qc/busco/short_summary.*.busco.txt",
    ])

    mc_dir = "prism_outputs/05_annotation/metacerberus/step_10-visualizeData/Protein_polished"
    mc_kegg_html = steal_metacerberus_sunburst(f"{mc_dir}/sunburst_KOFam_all_KEGG.html")
    mc_foam_html = steal_metacerberus_sunburst(f"{mc_dir}/sunburst_KOFam_all_FOAM.html")

    ma_dir = "prism_outputs/05_annotation/microbeannotator"
    ma_modules   = parse_microbeannotator(f"{ma_dir}/metabolic_summary__module_completeness.tab")
    ma_heatmap_b64 = read_binary_b64(f"{ma_dir}/metabolic_summary__heatmap.pdf")
    ma_barplot_b64  = read_binary_b64(f"{ma_dir}/metabolic_summary__barplot.pdf")

    data = {
        "contigs":    parse_assembly_info("prism_outputs/01_assembly/flye/assembly_info.txt"),
        "quast":      parse_quast("prism_outputs/02_quast/report.tsv"),
        "checkm2":    parse_checkm2("prism_outputs/06_qc/checkm2/quality_report.tsv"),
        "busco":      parse_busco(busco_path) if busco_path else {},
        "bakta":      parse_bakta_txt("prism_outputs/05_annotation/bakta/polished.txt"),
        "vsearch":    parse_vsearch("prism_outputs/08_taxonomy/vsearch/taxonomy_hit.tsv"),
        "nanoq":      parse_nanoq("prism_outputs/00_preprocessing/nanoq/raw_stats.json"),
        "nanoplot_html": read_file("prism_outputs/00_preprocessing/nanoplot/NanoPlot-NanoPlot-report.html"),
        "bakta_svg":  inline_svg("prism_outputs/05_annotation/bakta/polished.svg"),
        "quast_html": read_file("prism_outputs/02_quast/report.html"),
        "ani":        read_file("prism_outputs/08_taxonomy/fastani/ani_results.tsv"),
        "tree_nwk":   read_file("prism_outputs/08_taxonomy/phylogeny/tree.nwk"),
        "mc_kegg_html":    mc_kegg_html,
        "mc_foam_html":    mc_foam_html,
        "mc_rollup":       parse_mc_rollup("prism_outputs/05_annotation/metacerberus/step_09-parse/Protein_polished/rollup-counts_KOFam_all_KEGG.tsv"),
        "ma_modules":      ma_modules,
        "ma_heatmap_b64":  ma_heatmap_b64,
        "ma_barplot_b64":  ma_barplot_b64,
        "rgi":             parse_rgi("prism_outputs/05_annotation/rgi/rgi_results.txt"),
        "eggnog":          parse_eggnog("prism_outputs/05_annotation/eggnog/polished.emapper.annotations"),
        "interproscan":    parse_interproscan("prism_outputs/05_annotation/interproscan/polished.faa.tsv"),
        "gtdbtk":          parse_gtdbtk("prism_outputs/08_taxonomy/gtdbtk"),
        "filt_stats":      parse_fastq_stats(find_first(["prism_outputs/00_preprocessing/filtlong/filtered_reads.fastq.gz","prism_outputs/00_preprocessing/both/filtered_reads.fastq.gz"])),
        "basecall_model":  read_basecall_model("input/seqs.fastq.gz"),
        "mash":            parse_mash("prism_outputs/07_novel_genes/orthofinder/mash/distances.sorted.tsv"),
        "orthofinder":     parse_orthofinder("prism_outputs/07_novel_genes/orthofinder", "prism_outputs/05_annotation/bakta/polished.tsv"),
        "species_tree":    parse_species_tree("prism_outputs/07_novel_genes/orthofinder", parse_ref_names("prism_outputs/08_taxonomy/references/ncbi_dataset/data/assembly_data_report.jsonl"), args.sample),
    }

    html = generate_html(args.sample, data)

    with open(args.output, "w", encoding="utf-8") as f:
        f.write(html)

    size_mb = os.path.getsize(args.output) / 1_000_000
    print(f"[PRISM] Done — {args.output} ({size_mb:.1f} MB)")


if __name__ == "__main__":
    main()
