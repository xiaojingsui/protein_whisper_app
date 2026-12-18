import streamlit as st
import pandas as pd
import requests
import re
try:
    import streamlit.components.v1 as components
except Exception:  # removed in newer Streamlit versions; st.iframe is used instead
    components = None
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import base64
import gzip
import html
import io
import json
import os
import subprocess
import sys
import tempfile
import time
import inspect
from PIL import Image

# ============================================================
# MATPLOTLIB FONT CONFIGURATION (Force Arial for static plots)
# ============================================================
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'DejaVu Sans']

# ============================================================
# Page Configuration
# ============================================================
st.set_page_config(
    page_title="Protein Whisper",
    layout="wide",
    initial_sidebar_state="expanded" 
)

# ============================================================
# GLOBAL CSS & NAVIGATION STYLING
# ============================================================
st.markdown("""
    <style>
    /* --- 1. GLOBAL FONTS (FIXED) --- */
    html, body, p, h1, h2, h3, h4, h5, h6, li, a, label, button, input, select, textarea, th, td,
    [data-testid="stTextInput"] input {  /* <--- ADD THIS LINE */
        font-family: Arial, Helvetica, sans-serif !important;
    }
    
    /* --- 2. HEADER & SIDEBAR TOGGLE FIX --- */
    [data-testid="stHeader"] {
        background-color: transparent !important;
        height: 4rem !important;
        pointer-events: none !important;
        z-index: 1000001 !important;
    }
    .stTextInput > div > div > input,
    [data-testid="stNumberInput"] input {
        font-family: Arial, Helvetica, sans-serif !important;
        font-size: 14px !important;  /* <--- Adds consistency with labels/dropdowns */
    }
    
    [data-testid="stHeader"] button[title="View fullscreen"], 
    [data-testid="stHeader"] button[kind="header"] {
        pointer-events: auto !important;
        color: #445550 !important;
    }
    
    [data-testid="stDecoration"], [data-testid="stHeader"] > div:last-child {
        display: none !important;
    }

    /* --- 3. LAYOUT PADDING --- */
    .block-container {
        padding-top: 0rem !important; 
        padding-bottom: 5rem !important;
    }

    /* --- 4. CUSTOM NAVBAR --- */
    div[role="radiogroup"] {
        position: fixed !important;        
        top: 0 !important;                  
        left: 0 !important;                 
        width: 100vw !important;            
        z-index: 1000000 !important;    
        background-color: #FFFFFF;        
        display: flex !important;
        justify-content: center !important; 
        padding: 10px 0 !important; 
        align-items: center !important; 
        border-bottom: 1px solid #E0E0E0;
    }

    div[role="radiogroup"] label > div:first-child {
        display: none !important;
    }

    div[role="radiogroup"] label {
        margin-right: 0px !important;
        background-color: transparent !important;
        border: none !important;
    }

    div[role="radiogroup"] p {
        font-family: Arial, Helvetica, sans-serif !important;  
        font-size: 18px !important;
        font-weight: 600 !important;
        color: #445550 !important; 
        cursor: pointer;
        padding: 8px 20px;
        border-radius: 20px;
        transition: all 0.3s ease;
        background-color: transparent;
    }

    div[role="radiogroup"] p:hover {
        background-color: #F0FBFC;
        color: #006064 !important;
    }
    
    div[role="radiogroup"] label[data-testid="stRadioOption"] {
        background-color: transparent !important;
    }

    /* --- 5. LOGO STYLING --- */
    .logo-text {
        position: fixed;
        top: 12px;
        left: 25px;
        font-size: 22px;
        font-weight: bold;
        color: #445550;
        z-index: 1000002;
        font-family: Arial, Helvetica, sans-serif;
        pointer-events: none;
    }

    /* --- 6. TEXT-ONLY LINK BUTTONS --- */
    div[data-testid="stSidebar"] .stButton > button {
        background-color: transparent !important;
        border: none !important;
        box-shadow: none !important;
        color: #006064 !important;
        text-decoration: underline !important;
        padding: 0px !important;
        font-family: Arial, Helvetica, sans-serif !important;
    }

    div[data-testid="stSidebar"] .stButton > button:hover {
        color: #19CFE2 !important;       
        text-decoration: none !important;
    }
    
    div[data-testid="stSidebar"] .stButton > button:focus,
    div[data-testid="stSidebar"] .stButton > button:active {
        border: none !important;
        box-shadow: none !important;
        outline: none !important;
        color: #006064 !important;
        background-color: transparent !important;
    }

    /* --- 7. COMPARISON CHOOSER (Compare page): chips in the colors of the site --- */
    [data-testid="stMultiSelect"] span[data-tag],
    [data-testid="stMultiSelect"] span[data-baseweb="tag"] {
        background-color: #E3F1F2 !important;
        color: #1F4B4D !important;
    }
    [data-testid="stMultiSelect"] span[data-tag] span,
    [data-testid="stMultiSelect"] span[data-tag] button,
    [data-testid="stMultiSelect"] span[data-baseweb="tag"] span {
        color: #1F4B4D !important;
    }
    [data-testid="stMultiSelect"] span[data-baseweb="tag"] svg {
        fill: #1F4B4D !important;
    }

    /* --- 8. NAVBAR IN NARROW WINDOWS: the six tabs move beside the logo instead of over it --- */
    @media (max-width: 1320px) {
        div[role="radiogroup"] {
            justify-content: flex-end !important;
            padding-right: 12px !important;
            gap: 0.3rem !important;
        }
        div[role="radiogroup"] p {
            font-size: 16px !important;
            padding: 8px 9px;
        }
    }
    @media (max-width: 880px) {
        .logo-text {
            display: none;
        }
        div[role="radiogroup"] {
            justify-content: center !important;
            padding-right: 0 !important;
        }
    }
    @media (max-width: 700px) {
        div[role="radiogroup"] {
            gap: 0 !important;
            flex-wrap: nowrap !important;
        }
        div[role="radiogroup"] label {
            padding-left: 0 !important;
            padding-right: 0 !important;
            min-width: 0 !important;
        }
        div[role="radiogroup"] p {
            font-size: 14px !important;
            padding: 8px 6px;
            white-space: nowrap;
        }
    }
    @media (max-width: 560px) {
        div[role="radiogroup"] label > div > div:first-child:not([data-testid="stMarkdownContainer"]) {
            display: none !important;
        }
        div[role="radiogroup"] p {
            font-size: 12.5px !important;
            padding: 8px 4px;
        }
        div[role="radiogroup"] label:has(input:checked) p {
            color: #006064 !important;
            background-color: #F0FBFC;
        }
    }
    @media (max-width: 350px) {
        div[role="radiogroup"] p {
            font-size: 11.5px !important;
            padding: 8px 3px;
        }
    }
    </style>
""", unsafe_allow_html=True)

# ============================================================
# INJECT LOGO
# ============================================================
st.markdown('<div class="logo-text">ProteinWhisper</div>', unsafe_allow_html=True)

# ============================================================
# Data Loading & Caching
# ============================================================
DATA_FILE = "Table_S1A.xlsx"

def data_file_signature():
    """Size and modification time of the data file.

    The cached tables and summaries are tied to this value, so a replaced data file is read at the next
    page load. Without it, a running app keeps the table it loaded first, even after an update.
    """
    try:
        info = os.stat(DATA_FILE)
        return (info.st_size, int(info.st_mtime))
    except OSError:
        return None

# The two sheets are parsed in a short-lived helper process that stores them as pickle files in the temporary
# folder. Reading a 67 MB workbook takes about 600 MB of memory for a minute; done in the app's own process that
# memory stays taken for as long as the app runs, and the host stops an app that uses too much of it.
PREPARE_SHEETS = r"""
import os, sys
import pandas as pd
src, out_main, out_protein = sys.argv[1:4]
for sheet, target in ((0, out_main), ("Protein-level data", out_protein)):
    frame = pd.read_excel(src, sheet_name=sheet, header=3)
    frame.to_pickle(target + ".part")
    del frame
    os.replace(target + ".part", target)
"""

def read_data_sheet(signature, sheet):
    """One sheet of the data file (header in row 4), through the pickle files of the helper process when possible."""
    if signature is not None:
        try:
            folder = tempfile.gettempdir()
            names = {0: "main", "Protein-level data": "protein"}
            files = {key: os.path.join(folder, f"proteinwhisper_{signature[0]}_{signature[1]}_{key}.pkl") for key in names.values()}
            if not all(os.path.exists(path) for path in files.values()):
                subprocess.run([sys.executable, "-c", PREPARE_SHEETS, DATA_FILE, files["main"], files["protein"]],
                               check=True, timeout=900, capture_output=True)
            return pd.read_pickle(files[names[sheet]])
        except Exception:
            pass   # fall back to reading the workbook here
    return pd.read_excel(DATA_FILE, sheet_name=sheet, header=3)

# The two tables are shared by all visitors and must not be changed after they are loaded (cache_resource hands
# every session the same object; cache_data would hand each rerun of each session its own copy of about 90 MB).
@st.cache_resource(max_entries=1)
def load_table(signature):
    try:
        df = read_data_sheet(signature, 0)
        df["uniprot_id"] = df["Protein ID"].astype(str).str.split("|").str[1].str.strip()
        
        # Force Uppercase for Gene Symbol
        df["gene"] = df["Gene symbol"].astype(str).str.replace("CELE_", "", regex=False).str.strip().str.upper()
        
        # --- CLEANING DESCRIPTION LOGIC ---
        if "Protein names" in df.columns:
            df["desc"] = df["Protein names"].astype(str).str.split(";").str[0].str.split(" OS=").str[0].str.strip()
        elif "Description" in df.columns:
            df["desc"] = df["Description"].astype(str).str.split(" OS=").str[0].str.strip()
        else:
            df["desc"] = ""
            
        return df
    except FileNotFoundError:
        return pd.DataFrame()

@st.cache_resource(max_entries=1)
def load_abundance_table(signature):
    try:
        df2 = read_data_sheet(signature, "Protein-level data")
        df2["uniprot_id"] = df2["Protein ID"].astype(str).str.split("|").str[1].str.strip()
        df2["gene"] = df2["Gene symbol"].astype(str).str.replace("CELE_", "", regex=False).str.strip().str.upper()
        return df2
    except:
        return pd.DataFrame()

DATA_SIGNATURE = data_file_signature()
df = load_table(DATA_SIGNATURE)
abun_df = load_abundance_table(DATA_SIGNATURE)

# Stop if data didn't load
if df.empty:
    st.error("Data file 'Table_S1A.xlsx' not found or empty.")
    st.stop()

# ============================================================
# Helper Functions
# ============================================================
def extract_conditions(df):
    conds = []
    for col in df.columns:
        m = re.match(r"AvgLog₂\((.+)\)\.conformation", col)
        if m:
            conds.append(m.group(1))
    return sorted(set(conds))

def sort_conditions(conds):
    priority = [
        "wt day6/wt day1", "wt day9/wt day1",
        "Q35 day1/wt day1", "Q35 day6/wt day1", "Q35 day9/wt day1", "Q35/wt aging",
        "Q24/wt", "Q35/wt", "Q40/wt",
        "myosin-ts 15°C/wt 15°C", "myosin-ts 25°C/wt 25°C"
    ]
    ordered = [c for c in priority if c in conds]
    remaining = sorted(set(conds) - set(ordered))
    return ordered + remaining

conditions_raw = extract_conditions(df)
conditions = sort_conditions(conditions_raw)

# ============================================================
# Result Summaries (counts are computed from the loaded table)
# ============================================================
INTERACTION_CONDITION = "Q35/wt aging"

# What each comparison is. Replicate numbers are read from the table.
CONDITION_INFO = {
    "wt day6/wt day1": "Aging: wild-type (WT) animals at day 6 vs day 1 of adulthood.",
    "wt day9/wt day1": "Aging: wild-type (WT) animals at day 9 vs day 1 of adulthood.",
    "Q35 day1/wt day1": "Q35 aging: animals expressing Q35 in body wall muscle at day 1 vs WT animals at day 1 (aging experiment).",
    "Q35 day6/wt day1": "Q35 aging: Q35 animals at day 6 vs WT animals at day 1. Compare with *wt day6/wt day1* to see how aging differs in Q35 animals.",
    "Q35 day9/wt day1": "Q35 aging: Q35 animals at day 9 vs WT animals at day 1. Compare with *wt day9/wt day1* to see how aging differs in Q35 animals.",
    "Q35/wt aging": "Genotype × age interaction at day 9, log₂[(Q35 day 9 / Q35 day 1) / (WT day 9 / WT day 1)]. It tests whether a peptide changes with age differently in Q35 animals than in WT animals.",
    "Q24/wt": "PolyQ: day 1 adults expressing Q24 in body wall muscle vs age-matched WT animals. Q24 stays soluble throughout life.",
    "Q35/wt": "PolyQ: day 1 adults expressing Q35 in body wall muscle vs age-matched WT animals. Q35 aggregates in an age-dependent manner in early adulthood.",
    "Q40/wt": "PolyQ: day 1 adults expressing Q40 in body wall muscle vs age-matched WT animals. Q40 already forms aggregates in young adults.",
    "myosin-ts 15°C/wt 15°C": "Myosin-ts: *unc-54(e1301)* animals (G387R in myosin heavy chain B) vs WT animals at 15 °C, the permissive temperature, where myosin-ts animals move normally.",
    "myosin-ts 25°C/wt 25°C": "Myosin-ts: *unc-54(e1301)* animals (G387R in myosin heavy chain B) vs WT animals at 25 °C, the restrictive temperature, where myosin-ts misfolds and the animals are paralyzed.",
}

# What the study found for each group of comparisons.
CONDITION_FINDINGS = {
    "aging": "In the study, conformational change is the dominant feature of the aging proteome: about a quarter of the quantified proteins are affected by day 6 and about a third by day 9, whereas fewer than 20% change in solubility or in total abundance. The changes concentrate in the proteostasis network (chaperones such as HSP90 and TRiC, the proteasome and the ribosome) and map onto functional surfaces of these machines.",
    "q35aging": "In the study, Q35 and WT animals were followed over the same days of adulthood. Age-dependent changes specific to Q35 animals, captured by the genotype × age interaction (*Q35/wt aging*), concentrate in the same folding, degradation and translation machines that are remodeled in aged WT animals and in young polyQ animals.",
    "polyq": "In the study, the number of proteins with changed conformation scales with polyQ length (Q24 < Q35 < Q40). Changes are already present with soluble Q24 and precede changes in solubility and abundance. More than half of the proteins altered in each polyQ line are also altered in WT animals at day 9, and they extend beyond the muscle cells that express polyQ.",
    "myosin15": "In the study, many proteins already differ in conformation from WT at the permissive temperature, although the animals move normally. The chaperone response at this temperature is selective for the HSP-16 family of small heat shock proteins.",
    "myosin25": "In the study, conformational changes spread across the proteome at the restrictive temperature. They include sarcomeric proteins, chaperones, the ribosome and the proteasome.",
}

def condition_group(condition):
    if condition.startswith("wt day"):
        return "aging"
    if condition.startswith("Q35 day") or condition == INTERACTION_CONDITION:
        return "q35aging"
    if condition in ("Q24/wt", "Q35/wt", "Q40/wt"):
        return "polyq"
    if condition.startswith("myosin-ts 15"):
        return "myosin15"
    if condition.startswith("myosin-ts 25"):
        return "myosin25"
    return None

def replicate_count(condition):
    pattern = re.compile(r"Log₂\(" + re.escape(condition) + r"\)\.replicate\d+\.conformation")
    return sum(1 for col in df.columns if pattern.fullmatch(col))

def describe_condition(condition):
    text = CONDITION_INFO.get(condition, "")
    n = replicate_count(condition)
    if n:
        text = f"{text} {n} biological replicates.".strip()
    return text

def direction_labels(condition):
    """Wording for positive and negative values of a comparison (positive = less PK-accessible)."""
    if condition == INTERACTION_CONDITION:
        return ("less PK-accessible with age in Q35 than in WT",
                "more PK-accessible with age in Q35 than in WT")
    return ("less PK-accessible", "more PK-accessible")

def fold_text(log2fc):
    return f"{2 ** abs(float(log2fc)):.1f}-fold"

def pct_text(part, whole):
    if not whole:
        return "0%"
    value = 100.0 * part / whole
    return f"{value:.1f}%" if value < 10 else f"{value:.0f}%"

@st.cache_data(show_spinner=False)
def condition_summary(fc_cutoff, p_cutoff, signature):
    """Peptides and proteins with changed PK accessibility in every comparison (recomputed when the data file changes)."""
    rows = []
    for cond in conditions:
        avg = df[f"AvgLog₂({cond}).conformation"]
        adj = df[f"AdjPval({cond}).conformation"]
        quantified = avg.notna() & adj.notna()
        changed = quantified & (avg.abs() >= fc_cutoff) & (adj <= p_cutoff)
        rows.append({
            "condition": cond,
            "peptides_quantified": int(quantified.sum()),
            "proteins_quantified": int(df.loc[quantified, "uniprot_id"].nunique()),
            "peptides_changed": int(changed.sum()),
            "less": int((changed & (avg > 0)).sum()),
            "more": int((changed & (avg < 0)).sum()),
            "proteins_changed": int(df.loc[changed, "uniprot_id"].nunique()),
        })
    return pd.DataFrame(rows).set_index("condition")

DIRECTION_HELP = """
Proteinase K (PK) cuts exposed, flexible regions of native proteins. Each peptide reports on one region of the protein, and its value compares the two states named in the comparison (log₂ of first state / second state).

- **Less PK-accessible (positive values).** PK cuts the region less. The region has become more compact or more stably folded, or it is shielded by a ligand, client, cofactor or neighboring subunit, or by assembly into a complex or oligomer.
- **More PK-accessible (negative values).** PK cuts the region more. The region has locally unfolded or become more flexible, or it has lost an interaction that normally shields it, for example when a partner is released or a complex comes apart.

**Keep in mind**

- A peptide localizes a structural change to a region. It does not by itself say which of these mechanisms is responsible.
- Values are averages over all copies of the protein in the animal.
- Conformation is measured in the native soluble fraction. Protein that has moved to the insoluble pellet is not sampled; the solubility data show that part.
- Ratios are corrected for the change in the protein's abundance in the soluble lysate when that change is significant, so they report structure and not amount.
- Fully tryptic peptides decrease when PK cuts within them. Semi-tryptic peptides (one end made by PK) increase when PK cuts at that site. Values are oriented so that positive always means less accessible.
- The structure shown is the AlphaFold2 prediction, used for display. The measurements come from native lysates.
"""

def interpret_protein(gene, n_quant, n_less, n_more, condition):
    """Plain-language reading of the changed peptides of one protein."""
    n_changed = n_less + n_more
    if n_quant == 0:
        return f"No peptide of {gene} was quantified in this comparison."
    if n_changed == 0:
        return (f"No peptide of {gene} passes the cutoffs, so these data give no evidence that the conformation "
                f"of soluble {gene} differs between the two states. Lower the cutoffs in the sidebar to see smaller changes.")
    if condition == INTERACTION_CONDITION:
        return ("These regions change with age differently in Q35 animals than in WT animals. "
                "Select the *wt day9/wt day1* and *Q35 day9/wt day1* comparisons to see the change in each genotype.")
    protected = ("Protection is expected when a region becomes more compact or more stably folded, or when it is "
                 "covered by a binding partner or buried in a complex or oligomer.")
    exposed = ("Exposure is expected when a region unfolds or becomes more flexible, or when it loses an "
               "interaction that normally shields it.")
    if n_more == 0:
        return f"Every changed region is less PK-accessible (protected). {protected}"
    if n_less == 0:
        return f"Every changed region is more PK-accessible (exposed). {exposed}"
    both = ("Opposite changes within one protein are more consistent with a rearrangement, such as a change of "
            "conformational state or of binding partners, than with uniform unfolding or compaction.")
    if n_less >= 2 * n_more:
        return f"Most changed regions are less PK-accessible (protected) and some are more accessible. {protected} {both}"
    if n_more >= 2 * n_less:
        return f"Most changed regions are more PK-accessible (exposed) and some are less accessible. {exposed} {both}"
    return f"Changed regions move in both directions. {both}"

def mutation_site_mask(gene, condition, peptides):
    """Peptides whose change reflects the mutation itself and not PK accessibility.

    In myosin-ts animals the G387R substitution in UNC-54 creates a new trypsin cleavage site, so peptides
    that span residue 387 or begin at residue 388 report tryptic cleavage. They were excluded from the
    myosin analysis in the study.
    """
    if gene == "UNC-54" and condition.startswith("myosin-ts"):
        start = peptides["Start position"]
        end = peptides["End position"]
        return ((start <= 387) & (end >= 387)) | (start == 388)
    return pd.Series(False, index=peptides.index)

MUTATION_SITE_NOTE = ("In myosin-ts animals the G387R substitution creates a new trypsin cleavage site in UNC-54. "
                      "Peptides that span residue 387 or begin at residue 388 therefore report tryptic cleavage and "
                      "not PK accessibility. They were excluded from the myosin analysis in the study and are left "
                      "out of the reading above.")

def show_html(html_code, height):
    """Embed the interactive viewer. Newer Streamlit versions replace components.html with st.iframe."""
    if hasattr(components, "html"):
        try:
            components.html(html_code, height=height)
            return
        except Exception:
            pass
    st.iframe(html_code, height=height)

def show_fig_wide(fig):
    """Draw a matplotlib figure across the page width (works with old and new Streamlit versions)."""
    try:
        if "width" in inspect.signature(st.pyplot).parameters:
            st.pyplot(fig, width="stretch")
            return
    except (TypeError, ValueError):
        pass
    st.pyplot(fig, use_container_width=True)

# ============================================================
# Linear Peptide Map (peptides and protein domains along the sequence)
# ============================================================
DOMAIN_COLOR = "#b8b8b8"
LINKER_COLOR = "#6b6b6b"
BACKBONE_COLOR = "#e6e6e6"
MAX_DOMAIN_ROWS = 4

# PK-accessibility colors, as in Figure 2 of the manuscript (structures and site tracks)
PK_LESS_COLOR = "#7B3294"      # purple: decreased PK accessibility (protected)
PK_MORE_COLOR = "#00AEEF"      # blue: increased PK accessibility (exposed)
PK_NS_COLOR = "#B3B3B3"        # grey: not significant
PK_GRADIENT_MID = "#E6E6E6"    # middle of the fold-change heatmap
COLOR_MODE_DIRECTION = "PK accessibility (purple/blue)"
COLOR_MODE_HEATMAP = "Fold-change heatmap"
COLOR_MODE_TYPE = "Peptide type (red/cyan)"

CONFLICT_MIN_SHARE = 0.5       # two changed peptides conflict when they share at least this part of the shorter one

def conflicting_direction_mask(starts, ends, values, changed):
    """Changed peptides whose direction is contradicted by an overlapping changed peptide.

    Two changed peptides conflict when one is less and the other more PK-accessible and they share at least
    half of the shorter peptide. The direction at those residues is ambiguous. Returns one boolean per peptide.
    """
    conflict = np.zeros(len(starts), dtype=bool)
    idx = np.flatnonzero(np.asarray(changed, dtype=bool))
    if len(idx) < 2:
        return conflict
    s = np.asarray(starts, dtype=float)[idx]
    e = np.asarray(ends, dtype=float)[idx]
    v = np.asarray(values, dtype=float)[idx]
    shared = np.minimum(e[:, None], e[None, :]) - np.maximum(s[:, None], s[None, :]) + 1
    length = e - s + 1
    shorter = np.minimum(length[:, None], length[None, :])
    opposite = (v[:, None] * v[None, :]) < 0
    conflict[idx] = ((shared > 0) & (shared >= CONFLICT_MIN_SHARE * shorter) & opposite).any(axis=1)
    return conflict

def toggle_map_conflicts():
    """Button under the linear peptide map: add or hide the peptides with conflicting directions."""
    st.session_state["map_show_conflicts"] = not st.session_state.get("map_show_conflicts", False)

def toggle_map_ns():
    """Button under the linear peptide map: add or hide the peptides that do not pass the cutoffs."""
    st.session_state["map_show_ns"] = not st.session_state.get("map_show_ns", False)

def stretch_kwargs(widget):
    """Keyword that makes a widget fill its column (works with old and new Streamlit versions)."""
    try:
        if "width" in inspect.signature(widget).parameters:
            return {"width": "stretch"}
    except (TypeError, ValueError):
        pass
    return {"use_container_width": True}

def keep_choice(key, default, valid=None):
    """Give a widget back the value it had when it was last on the page.

    Streamlit forgets a widget while it is not drawn, for example on another tab. remember_choice keeps the
    last value under a second name, and this function hands it back before the widget is drawn again.
    """
    if key in st.session_state:
        return
    value = st.session_state.get("kept_" + key, default)
    if valid is not None:
        if isinstance(value, (list, tuple)):
            value = [v for v in value if v in valid]
        elif value not in valid:
            value = default
    st.session_state[key] = value

def remember_choice(key, value):
    st.session_state["kept_" + key] = value

def columns_bottom(spec):
    """Columns whose content is aligned at the bottom (plain columns in Streamlit versions without that option)."""
    try:
        if "vertical_alignment" in inspect.signature(st.columns).parameters:
            return st.columns(spec, vertical_alignment="bottom")
    except (TypeError, ValueError):
        pass
    return st.columns(spec)

def show_color_key(items):
    """One line of color swatches with labels, in the style of a caption."""
    swatches = "".join(
        f'<span style="white-space:nowrap;margin-right:18px;">'
        f'<span style="display:inline-block;width:11px;height:11px;border-radius:2px;background:{color};'
        f'margin-right:6px;vertical-align:-1px;"></span>{label}</span>'
        for color, label in items
    )
    st.markdown(
        f'<div style="font-family:Arial,Helvetica,sans-serif;font-size:14px;color:rgba(49,51,63,0.6);margin:2px 0 12px 0;">'
        f'<span style="margin-right:10px;">Peptide colors:</span>{swatches}</div>',
        unsafe_allow_html=True,
    )
# The map keeps its own font list, so it looks the same on a server without Arial and on every rerun.
MAP_FONT = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "axes.unicode_minus": False}

# Domain boundaries used in the figures of the study (C. elegans numbering).
# Each segment: (label, full name, start, end, is_linker)
CURATED_DOMAINS = {
    "Q18688": [  # DAF-21 (HSP90)
        ("NTD", "N-terminal ATP-binding domain", 2, 224, False),
        ("", "Charged linker", 225, 243, True),
        ("MD", "Middle domain", 244, 497, False),
        ("", "Linker between the middle and C-terminal domains", 498, 526, True),
        ("CTD", "C-terminal dimerization domain", 527, 702, False),
    ],
    "Q9GZH5": [  # RPN-1
        ("NTD", "RPN1 N-terminal domain", 44, 340, False),
        ("toroid", "Toroid", 345, 632, False),
        ("toroid", "Toroid", 716, 868, False),
        ("CTD", "RPN1 C-terminal domain", 919, 972, False),
    ],
    "Q09289": [  # RPN-13
        ("PRU", "Pru domain", 13, 131, False),
        ("DEUBAD", "DEUBAD domain", 239, 346, False),
    ],
    "Q23451": [  # RAD-23
        ("UBL", "Ubiquitin-like domain", 3, 80, False),
        ("UBA", "UBA domain", 127, 167, False),
        ("UBA", "UBA domain", 270, 320, False),
    ],
}

INTERPRO_API = "https://www.ebi.ac.uk/interpro/api/"
INTERPRO_RETRY_AFTER_S = 120

@st.cache_data(show_spinner=False)
def fetch_interpro_entries(uniprot):
    """InterPro entries matched to a protein, with their positions (raises when InterPro cannot be read)."""
    url = f"{INTERPRO_API}entry/interpro/protein/uniprot/{uniprot.strip().upper()}/"
    params = {"page_size": 200}
    length = None
    entries = []
    for _page in range(5):
        payload = None
        status = None
        for attempt in range(2):
            response = requests.get(url, params=params, headers={"Accept": "application/json"}, timeout=8)
            status = response.status_code
            if status == 200:
                payload = response.json()
                break
            if status in (204, 404):  # the protein has no InterPro entries, or InterPro does not know it
                return {"length": length, "entries": entries}
            if attempt == 0:
                time.sleep(1.0)
        if payload is None:
            raise RuntimeError(f"InterPro answered HTTP {status}")

        for item in payload.get("results", []):
            meta = item.get("metadata", {})
            name = meta.get("name")
            if isinstance(name, dict):
                name = name.get("name") or name.get("short")
            for prot in item.get("proteins", [])[:1]:
                if length is None and prot.get("protein_length"):
                    length = int(prot["protein_length"])
                for loc in prot.get("entry_protein_locations") or []:
                    for frag in loc.get("fragments", []):
                        if frag.get("start") is None or frag.get("end") is None:
                            continue
                        entries.append({
                            "accession": meta.get("accession") or "",
                            "name": str(name or ""),
                            "type": meta.get("type") or "",
                            "start": int(frag["start"]),
                            "end": int(frag["end"]),
                        })
        next_url = payload.get("next")
        if not (isinstance(next_url, str) and next_url.startswith(INTERPRO_API)):
            break
        url, params = next_url, None
    return {"length": length, "entries": entries}

def load_interpro_entries(uniprot):
    """fetch_interpro_entries, or None when InterPro cannot be read (then not asked again for two minutes)."""
    failed = st.session_state.setdefault("interpro_failed", {})
    if time.time() - failed.get(uniprot, 0) < INTERPRO_RETRY_AFTER_S:
        return None
    try:
        return fetch_interpro_entries(uniprot)
    except Exception:
        failed[uniprot] = time.time()
        return None

def short_domain_label(name):
    label = str(name)
    for suffix in (" domain superfamily", " superfamily", " domain"):
        if label.lower().endswith(suffix):
            label = label[: -len(suffix)]
            break
    return label.strip(" ,")

def get_protein_domains(uniprot):
    """Domains for the linear map.

    Returns (domains, protein_length, source, available). Domains are InterPro entries of type "domain";
    proteins without one use InterPro homologous superfamilies (structural domains). The four proteins
    with curated boundaries in the study use those. available is False when InterPro could not be read.
    """
    info = load_interpro_entries(uniprot)
    length = info["length"] if info else None

    if uniprot in CURATED_DOMAINS:
        domains = [
            {"label": label, "name": name, "accession": "", "start": start, "end": end, "linker": linker}
            for label, name, start, end, linker in CURATED_DOMAINS[uniprot]
        ]
        return domains, length, "boundaries used in the figures of the study", True

    if info is None:
        return [], None, None, False

    source = "InterPro entries of type domain"
    selected = [e for e in info["entries"] if e["type"] == "domain"]
    if not selected:
        selected = [e for e in info["entries"] if e["type"] == "homologous_superfamily"]
        source = "InterPro homologous superfamilies (this protein has no InterPro entry of type domain)"
    seen = set()
    domains = []
    for e in selected:
        key = (e["accession"], e["start"], e["end"])
        if key in seen or e["end"] < e["start"]:
            continue
        seen.add(key)
        domains.append({"label": short_domain_label(e["name"]), "name": e["name"], "accession": e["accession"],
                        "start": e["start"], "end": e["end"], "linker": False})
    return domains, length, (source if domains else None), True

def assign_domain_rows(domains):
    """Put overlapping domains on separate rows, longest first. Returns the number of rows.

    Two domains that share only a few boundary residues (at most 10, and at most a fifth of the
    shorter one) stay on the same row.
    """
    rows = []
    for dom in sorted(domains, key=lambda d: (-(d["end"] - d["start"]), d["start"])):
        length = dom["end"] - dom["start"] + 1
        for i, placed in enumerate(rows):
            clash = False
            for other in placed:
                shared = min(dom["end"], other["end"]) - max(dom["start"], other["start"]) + 1
                allowed = min(10, 0.2 * min(length, other["end"] - other["start"] + 1))
                if shared > allowed:
                    clash = True
                    break
            if not clash:
                placed.append(dom)
                dom["row"] = i
                break
        else:
            rows.append([dom])
            dom["row"] = len(rows) - 1
    return len(rows)

def residue_ticks(length):
    for step in (10, 25, 50, 100, 200, 250, 500, 1000, 2000, 2500, 5000):
        if length / step <= 10:
            break
    ticks = [1] + list(range(step, length, step)) + [length]
    if len(ticks) > 2 and (ticks[-1] - ticks[-2]) < 0.06 * length:
        ticks = ticks[:-2] + [ticks[-1]]
    return ticks

def draw_peptide_bars(ax, peptides_df, length):
    """One bar per peptide at its residues: bar up = less PK-accessible, bar down = more PK-accessible."""
    values = peptides_df["log2fc"].astype(float)
    order = values.abs().sort_values(ascending=False).index
    for significant in (False, True):          # grey bars first, colored bars on top
        part = peptides_df.loc[order]
        part = part[part["is_significant"] == significant]
        if part.empty:
            continue
        starts = part["start"].astype(float).values
        ends = part["end"].astype(float).values
        # a peptide stays visible on very long proteins: at least about 2 (grey) or 4 (colored) pixels wide
        min_width = length * (0.002 if significant else 0.001)
        centers = (starts + ends) / 2
        heights = part["log2fc"].astype(float).values
        widths = np.maximum(ends - starts + 1, min_width)
        colors = np.array(list(part["color"]), dtype=object)
        flagged = np.zeros(len(part), dtype=bool)
        if significant and "conflict" in part.columns:
            flagged = part["conflict"].values.astype(bool)
        if (~flagged).any():
            ax.bar(centers[~flagged], heights[~flagged], width=widths[~flagged], color=list(colors[~flagged]),
                   linewidth=0, zorder=3 if significant else 2)
        if flagged.any():      # direction contradicted by an overlapping peptide: pale fill, outline in the same color
            ax.bar(centers[flagged], heights[flagged], width=widths[flagged],
                   color=[mcolors.to_rgba(c, 0.28) for c in colors[flagged]], edgecolor=list(colors[flagged]),
                   linewidth=0.7, zorder=3.5)

def draw_domain_rows(fig, add_axes, y_rows_top, rows, domains, length, width, gene, FS, H_ROW):
    """Domain bar(s) under the peptides; the bottom one carries the residue axis."""
    row_axes = []
    for i in range(rows):
        axd = add_axes(y_rows_top - (i + 1) * H_ROW, H_ROW)
        axd.set_xlim(0.5, length + 0.5)
        axd.set_ylim(0, 1)
        axd.set_yticks([])
        axd.set_xticks([])
        for side in ("top", "right", "left", "bottom"):
            axd.spines[side].set_visible(False)
        axd.add_patch(plt.Rectangle((1, 0.14), length - 1, 0.72, facecolor=BACKBONE_COLOR, linewidth=0, zorder=1))
        row_axes.append(axd)

    labels = []
    for dom in domains:
        if dom.get("row", 0) >= rows:
            continue
        axd = row_axes[dom["row"]]
        axd.add_patch(plt.Rectangle((dom["start"], 0.14), max(dom["end"] - dom["start"], 1), 0.72,
                                    facecolor=LINKER_COLOR if dom.get("linker") else DOMAIN_COLOR,
                                    edgecolor="white", linewidth=0.6, zorder=3))
        box_px = (dom["end"] - dom["start"]) / length * width * fig.dpi * 0.94
        if dom.get("label") and box_px >= 2.5 * FS:     # a box too narrow for about two letters gets no label
            text = axd.text((dom["start"] + dom["end"]) / 2, 0.48, dom["label"], ha="center", va="center",
                            color="black", fontsize=FS - 0.5, zorder=4, clip_on=True)
            labels.append((text, dom, box_px))

    # keep a domain label only as far as it fits inside its box
    if labels:
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for text, dom, box_px in labels:
            label = dom["label"]
            full_px = text.get_window_extent(renderer).width
            if full_px <= box_px:
                continue
            label = label[: max(int(len(label) * box_px / full_px), 3)]   # close to the fit, then trim
            text.set_text(label.rstrip(" ,-") + "…")
            while text.get_window_extent(renderer).width > box_px and len(label) > 3:
                label = label[:-1]
                text.set_text(label.rstrip(" ,-") + "…")
            if text.get_window_extent(renderer).width > box_px:
                text.set_text("")

    axis = row_axes[-1]
    axis.set_xticks(residue_ticks(length))
    axis.tick_params(axis="x", labelsize=FS, width=0.6, length=3)
    axis.spines["bottom"].set_visible(True)
    axis.spines["bottom"].set_linewidth(0.6)
    axis.set_xlabel(f"{gene} residue", fontsize=FS)

def draw_linear_map(gene, condition, peptides_df, domains, n_rows, length, fc_cutoff, pos_label, neg_label):
    """Linear peptide map: one bar per peptide at its residues over a domain bar with the residue axis."""
    FW = 10.0                                   # figure width in inches
    LEFT, RIGHT = 0.85, 0.25
    H_TOP, H_STRIP, GAP, H_ROW, H_AXIS = 0.30, 1.55, 0.10, 0.30, 0.55
    rows = min(max(n_rows, 1), MAX_DOMAIN_ROWS)
    FH = H_TOP + H_STRIP + GAP + rows * H_ROW + H_AXIS
    FS = 9
    fig = plt.figure(figsize=(FW, FH), dpi=200)
    width = FW - LEFT - RIGHT

    def add_axes(bottom_in, height_in):
        return fig.add_axes([LEFT / FW, bottom_in / FH, width / FW, height_in / FH])

    # ---- PK-accessibility strip (bar up = less accessible, bar down = more accessible) ----
    y_strip = FH - H_TOP - H_STRIP
    ax = add_axes(y_strip, H_STRIP)
    values = peptides_df["log2fc"].astype(float)
    draw_peptide_bars(ax, peptides_df, length)
    ax.axhline(0, color="0.35", linewidth=0.6, zorder=4)
    if fc_cutoff > 0:
        for guide in (fc_cutoff, -fc_cutoff):
            ax.axhline(guide, color="0.55", linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)
    hi = max(float(values.max()) if len(values) else 0.0, fc_cutoff, 0.0) + 0.4
    lo = min(float(values.min()) if len(values) else 0.0, -fc_cutoff, 0.0) - 0.4
    ax.set_xlim(0.5, length + 0.5)
    ax.set_ylim(lo, hi)
    ax.set_xticks([])
    ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=5, integer=True))
    ax.tick_params(axis="y", labelsize=FS, width=0.6, length=3)
    ax.set_ylabel(f"Log₂ ({condition})", fontsize=FS)
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_linewidth(0.6)
    ax.text(0.0, 1.03, f"Bar up: {pos_label}.   Bar down: {neg_label}.", transform=ax.transAxes,
            fontsize=FS - 1, color="0.35", ha="left", va="bottom")

    # ---- domain bar(s); the bottom one carries the residue axis ----
    draw_domain_rows(fig, add_axes, y_strip - GAP, rows, domains, length, width, gene, FS, H_ROW)
    return fig

def text_width_in(texts, fontsize):
    """Width in inches of the widest of several one-line texts, in the font that is in use."""
    probe = plt.figure(figsize=(1, 1), dpi=100)
    renderer = probe.canvas.get_renderer()
    widest = 0.0
    for text in texts:
        item = probe.text(0, 0, str(text), fontsize=fontsize)
        widest = max(widest, item.get_window_extent(renderer).width / probe.dpi)
    plt.close(probe)
    return widest

def draw_compare_map(gene, tracks, domains, n_rows, length, fc_cutoff):
    """Peptide maps of several comparisons on one residue axis: one strip per comparison over the domain bar.

    tracks: one dict per comparison with condition, group, note (text under the name), n_quant and peptides
    (the bars to draw: start, end, log2fc, is_significant, color and conflict). Every strip has the same
    log2 scale, so the height of a bar can be compared between comparisons.
    """
    FW, FS = 10.0, 9
    FS_SMALL = FS - 1.5
    n = len(tracks)
    H_STRIP = 0.95 if n <= 3 else (0.72 if n <= 6 else 0.54)
    GAP_STRIP, GAP_GROUP = 0.10, 0.10            # between strips, and added between experiments
    H_TOP, GAP, H_ROW, H_AXIS, RIGHT = 0.32, 0.12, 0.30, 0.55, 0.25
    label_width = max(text_width_in([t["condition"] for t in tracks], FS),
                      text_width_in([t["note"] for t in tracks], FS_SMALL))
    LEFT = min(max(label_width + 0.62, 1.5), 3.4)      # names, then the tick numbers of the log2 axis
    rows = min(max(n_rows, 1), MAX_DOMAIN_ROWS)
    group_breaks = sum(1 for a, b in zip(tracks, tracks[1:]) if a["group"] != b["group"])
    FH = H_TOP + n * H_STRIP + (n - 1) * GAP_STRIP + group_breaks * GAP_GROUP + GAP + rows * H_ROW + H_AXIS
    fig = plt.figure(figsize=(FW, FH), dpi=200)
    width = FW - LEFT - RIGHT

    def add_axes(bottom_in, height_in):
        return fig.add_axes([LEFT / FW, bottom_in / FH, width / FW, height_in / FH])

    drawn = [float(v) for t in tracks for v in t["peptides"]["log2fc"]] if tracks else []
    top = max(max(drawn, default=0.0), fc_cutoff, 0.0)
    bottom = min(min(drawn, default=0.0), -fc_cutoff, 0.0)
    hi, lo = top + 0.4, bottom - 0.4
    y_ticks = sorted({0, int(np.floor(top)), int(np.ceil(bottom))})      # zero and the last whole number on each side

    fig.text(LEFT / FW, (FH - H_TOP + 0.07) / FH,
             "Bar up: less PK-accessible.   Bar down: more PK-accessible.   Bar height: log₂ change, same scale in every row.",
             fontsize=FS - 1, color="0.35", ha="left", va="bottom")

    y = FH - H_TOP
    for i, track in enumerate(tracks):
        if i and track["group"] != tracks[i - 1]["group"]:
            y -= GAP_GROUP
        y -= H_STRIP
        ax = add_axes(y, H_STRIP)
        if len(track["peptides"]):
            draw_peptide_bars(ax, track["peptides"], length)
        ax.axhline(0, color="0.35", linewidth=0.6, zorder=4)
        if fc_cutoff > 0:
            for guide in (fc_cutoff, -fc_cutoff):
                ax.axhline(guide, color="0.55", linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)
        ax.set_xlim(0.5, length + 0.5)
        ax.set_ylim(lo, hi)
        ax.set_xticks([])
        ax.set_yticks(y_ticks)
        ax.tick_params(axis="y", labelsize=FS_SMALL, width=0.6, length=3)
        for side in ("top", "right", "bottom"):
            ax.spines[side].set_visible(False)
        ax.spines["left"].set_linewidth(0.6)
        if track["n_quant"] == 0:
            ax.text(0.5, 0.5, "not quantified in this comparison", transform=ax.transAxes, ha="center", va="center",
                    fontsize=FS_SMALL, color="0.5", zorder=5)
        x_label = (LEFT - 0.46) / FW
        y_mid = y + H_STRIP / 2
        fig.text(x_label, (y_mid + 0.085) / FH, track["condition"], ha="right", va="center", fontsize=FS, color="0.1")
        fig.text(x_label, (y_mid - 0.085) / FH, track["note"], ha="right", va="center", fontsize=FS_SMALL, color="0.4")
        y -= GAP_STRIP

    draw_domain_rows(fig, add_axes, y + GAP_STRIP - GAP, rows, domains, length, width, gene, FS, H_ROW)
    return fig

# ============================================================
# Solubility and total abundance strip
# ============================================================
ABUND_UP, ABUND_DOWN = "#C8433B", "#4A6FD0"            # increase / decrease that passes the filter settings
ABUND_NS_FILL, ABUND_NS_EDGE = "#D9D9D9", "#8C8C8C"     # change that does not pass them
ABUND_INK, ABUND_META = "#222222", "#6B6B6B"
ABUND_DPI, ABUND_PX_PER_IN = 200, 100                   # drawn at 200 dpi, shown at half that size (sharp on any screen)

def fdr_text(pval):
    if pval < 0.001:
        return f"{pval:.0e}".replace("e-0", "e-")
    return f"{pval:.2g}"

def draw_abundance_strip(rows, condition, fc_cutoff, p_cutoff):
    """Soluble, pellet and total abundance on one log2 axis.

    rows: dicts with label, fc (mean log2 change), p (adjusted P-value) and reps (the replicate values).
    A bar is colored when it passes the cutoffs; the change and the FDR are written at the right.
    """
    FS, FS2, FS3 = 10, 9, 8          # points; on the page 1 point is about 1.4 px
    n = len(rows)
    W, LEFT, PLOT, ROW, TOP, BOT = 4.8, 0.66, 2.15, 0.28, 0.06, 0.50
    gap = 0.10 if n > 1 and rows[-1]["label"] == "Total" else 0.0
    H = TOP + n * ROW + gap + BOT
    fig = plt.figure(figsize=(W, H), dpi=ABUND_DPI)
    ax = fig.add_axes([LEFT / W, BOT / H, PLOT / W, (n * ROW + gap) / H])

    centers, y = [], n * ROW + gap
    for i, row in enumerate(rows):
        if gap and i == n - 1:
            y -= gap
        y -= ROW
        centers.append(y + ROW / 2)

    for row, yc in zip(rows, centers):
        passed = abs(row["fc"]) >= fc_cutoff and row["p"] <= p_cutoff
        face = (ABUND_UP if row["fc"] > 0 else ABUND_DOWN) if passed else ABUND_NS_FILL
        ax.barh(yc, row["fc"], height=ROW * 0.62, color=face, edgecolor=face if passed else ABUND_NS_EDGE,
                linewidth=0.6, zorder=2)
        if row["reps"]:
            spread = np.linspace(-1, 1, len(row["reps"])) * ROW * 0.16 if len(row["reps"]) > 1 else np.zeros(1)
            ax.scatter(row["reps"], yc + spread, s=9, color=ABUND_INK, edgecolor="white", linewidth=0.4, zorder=3)
        fold = 2 ** abs(row["fc"])
        change = ("↑ " if row["fc"] > 0 else "↓ ") + (f"{fold:.1f}-fold" if fold < 100 else f"{fold:.0f}-fold")
        ax.text(1.04, yc, change, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=FS2,
                color=ABUND_INK if passed else ABUND_META, fontweight="bold" if passed else "normal")
        ax.text(1.04 + 0.98 / PLOT, yc, f"FDR {fdr_text(row['p'])}", transform=ax.get_yaxis_transform(),
                ha="left", va="center", fontsize=FS2, color=ABUND_META)

    ax.axvline(0, color="0.35", linewidth=0.6, zorder=4)
    if fc_cutoff > 0:
        for guide in (-fc_cutoff, fc_cutoff):
            ax.axvline(guide, color="0.6", linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)
    everything = [x for row in rows for x in [row["fc"], *row["reps"]]]
    lo = min(min(everything), -fc_cutoff, 0.0)
    hi = max(max(everything), fc_cutoff, 0.0)
    pad = 0.08 * (hi - lo) if hi > lo else 0.5
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_ylim(0, n * ROW + gap)
    ax.set_yticks(centers)
    ax.set_yticklabels([row["label"] for row in rows], fontsize=FS)
    ax.tick_params(axis="y", length=0, pad=5)
    ax.tick_params(axis="x", labelsize=FS3, width=0.6, length=3, direction="out")
    if (hi - lo) + 2 * pad <= 7:
        ax.xaxis.set_major_locator(plt.MultipleLocator(1))
    else:
        ax.xaxis.set_major_locator(plt.MaxNLocator(nbins=6, integer=True))
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_linewidth(0.6)
    ax.set_xlabel(f"Log₂ ({condition})", fontsize=FS2, labelpad=2)
    return fig

def show_fig(fig):
    """Draw a matplotlib figure at its own size (works with old and new Streamlit versions)."""
    try:
        if "width" in inspect.signature(st.pyplot).parameters:
            st.pyplot(fig, width="content")
            return
    except (TypeError, ValueError):
        pass
    st.pyplot(fig, use_container_width=False)

# ============================================================
# Peptide table for the structure, the volcano plot and the maps
# ============================================================
TYPE_FULL_COLOR, TYPE_SEMI_COLOR = "#E1341E", "#1ECBE1"     # peptide-type color mode: fully tryptic / semi-tryptic

def build_viz_df(peps, avg_col, pval_col, color_mode, maxfc=None):
    """One row per quantified peptide: residues, log2 change, -log10 FDR, sequence, color and significance.

    peps: the peptides of one protein quantified in one comparison, with the column is_sig.
    maxfc: range of the fold-change heatmap; by default the largest change among these peptides.
    Returns (table, colormap, normalization); the last two are None when there is no peptide.
    """
    viz_data = []
    cmap = norm = None
    if not peps.empty:
        fc_vals = peps[avg_col].astype(float)
        if maxfc is None:
            maxfc = float(fc_vals.abs().max())
        if maxfc == 0: maxfc = 1.0

        # blue (more PK-accessible, negative) - light grey - purple (less PK-accessible, positive)
        cmap = mcolors.LinearSegmentedColormap.from_list(
            "pk_accessibility", [PK_MORE_COLOR, PK_GRADIENT_MID, PK_LESS_COLOR])
        norm = mcolors.TwoSlopeNorm(vmin=-maxfc, vcenter=0, vmax=maxfc)

        for _, row in peps.iterrows():
            start, end = row["Start position"], row["End position"]
            if pd.isna(start) or pd.isna(end): continue

            fc = float(row[avg_col])
            pval = float(row[pval_col])
            is_sig = row["is_sig"]

            if not is_sig:
                color = PK_NS_COLOR          # non-significant peptides
            elif color_mode == COLOR_MODE_TYPE:
                color = TYPE_FULL_COLOR if row["Peptide type"] == "full" else TYPE_SEMI_COLOR
            elif color_mode == COLOR_MODE_HEATMAP:
                color = mcolors.to_hex(cmap(norm(fc)))
            else:
                color = PK_LESS_COLOR if fc > 0 else PK_MORE_COLOR

            viz_data.append({
                "start": start,
                "end": end,
                "color": color,
                "log2fc": fc,
                "neg_log_p": -np.log10(pval + 1e-300),
                "sequence": row["Peptide sequence"],
                "is_significant": bool(is_sig)
            })
    return pd.DataFrame(viz_data), cmap, norm

# ============================================================
# Compare page: one protein across the comparisons
# ============================================================
def abundance_change(prot_abun, condition, suffix):
    """Mean log2 change and adjusted P-value of a protein in one fraction, or None when there is no value."""
    fc_col = f"AvgLog₂({condition}).{suffix}"
    pval_col = f"AdjPval({condition}).{suffix}"
    if prot_abun.empty or fc_col not in prot_abun.columns or pd.isna(prot_abun[fc_col].values[0]):
        return None
    pval = 1.0
    if pval_col in prot_abun.columns and pd.notna(prot_abun[pval_col].values[0]):
        pval = float(prot_abun[pval_col].values[0])
    return float(prot_abun[fc_col].values[0]), pval

COMPARE_TABLE_CSS = (
    "<style>"
    "table.pwc{border-collapse:collapse !important;font-size:14px;margin:0;min-width:600px;}"
    "table.pwc th,table.pwc td{border:none !important;border-bottom:1px solid rgba(128,128,128,0.22) !important;"
    "padding:6px 10px !important;white-space:nowrap;text-align:right !important;}"
    "table.pwc th{font-weight:600;vertical-align:bottom;line-height:1.25;}"
    "table.pwc .pwc-l{text-align:left !important;}"
    "table.pwc th.pwc-span{text-align:center !important;font-size:13px;opacity:0.7;"
    "border-bottom:1px solid rgba(128,128,128,0.5) !important;}"
    "table.pwc td{font-variant-numeric:tabular-nums;}"
    "table.pwc tr.pwc-sep td{border-top:2px solid rgba(128,128,128,0.45) !important;}"
    "table.pwc .pwc-dim{opacity:0.45;}"
    "table.pwc .pwc-dot{display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:6px;vertical-align:-1px;}"
    "table.pwc .pwc-bar{display:flex;width:96px;height:10px;background:rgba(128,128,128,0.14);border-radius:2px;overflow:hidden;}"
    "table.pwc .pwc-arrow{font-size:10px;margin-right:3px;vertical-align:1px;}"
    "</style>"
)
COMPARE_BAR_PX = 96

def compare_table_html(rows, fc_cutoff, p_cutoff):
    """Summary table of the Compare page: one row per comparison (peptide counts and protein-level changes)."""
    def count_cell(value, dim_zero=True):
        cls = ' class="pwc-dim"' if (dim_zero and value == 0) else ""
        return f"<td{cls}>{value:,}</td>"

    def protein_cell(change, measured):
        if change is None:
            tip = "Not quantified for this protein" if measured else "Not measured in this comparison"
            return f'<td class="pwc-dim" title="{tip}">–</td>'
        fc, pval = change
        passed = abs(fc) >= fc_cutoff and pval <= p_cutoff
        fold = 2 ** abs(fc)
        fold_label = f"{fold:.1f}-fold" if fold < 100 else f"{fold:.0f}-fold"
        tip = html.escape(f"log₂ = {fc:+.2f}, FDR = {fdr_text(pval)}")
        arrow = "▲" if fc > 0 else "▼"
        if passed:
            color = ABUND_UP if fc > 0 else ABUND_DOWN
            return (f'<td title="{tip}"><span class="pwc-arrow" style="color:{color};">{arrow}</span>'
                    f'<strong>{fold_label}</strong></td>')
        return f'<td class="pwc-dim" title="{tip}"><span class="pwc-arrow">{arrow}</span>{fold_label}</td>'

    max_changed = max((r["n_changed"] for r in rows), default=0)
    body = []
    for i, r in enumerate(rows):
        sep = ' class="pwc-sep"' if i and r["group"] != rows[i - 1]["group"] else ""
        name = html.escape(r["condition"])
        if r["condition"] == INTERACTION_CONDITION:
            name += ' <span class="pwc-dim">(interaction)</span>'
        if r["n_quant"] == 0:
            peptide_cells = '<td class="pwc-dim">0</td>' + '<td class="pwc-dim">–</td>' * 3 + "<td></td>"
        else:
            less_px = more_px = 0
            if max_changed:
                less_px = max(int(round(COMPARE_BAR_PX * r["n_less"] / max_changed)), 3 if r["n_less"] else 0)
                more_px = max(int(round(COMPARE_BAR_PX * r["n_more"] / max_changed)), 3 if r["n_more"] else 0)
            bar = (f'<div class="pwc-bar" title="{r["n_less"]} less and {r["n_more"]} more PK-accessible">'
                   f'<div style="width:{less_px}px;background:{PK_LESS_COLOR};"></div>'
                   f'<div style="width:{more_px}px;background:{PK_MORE_COLOR};"></div></div>')
            peptide_cells = (f'<td>{r["n_quant"]:,}</td>'
                             + (f'<td><strong>{r["n_changed"]:,}</strong></td>' if r["n_changed"] else '<td class="pwc-dim">0</td>')
                             + count_cell(r["n_less"]) + count_cell(r["n_more"]) + f"<td>{bar}</td>")
        protein_cells = "".join(protein_cell(r[key], r["measured"][key]) for key in ("soluble", "pellet", "total"))
        body.append(f'<tr{sep}><td class="pwc-l">{name}</td>{peptide_cells}{protein_cells}</tr>')

    head = (
        '<tr><th class="pwc-l" rowspan="2">Comparison</th>'
        '<th class="pwc-span" colspan="5">Peptides (PK accessibility)</th>'
        '<th class="pwc-span" colspan="3">Protein level</th></tr>'
        '<tr><th>Quantified</th><th>Changed</th>'
        f'<th><span class="pwc-dot" style="background:{PK_LESS_COLOR};"></span>Less<br>accessible</th>'
        f'<th><span class="pwc-dot" style="background:{PK_MORE_COLOR};"></span>More<br>accessible</th>'
        '<th></th><th>Soluble</th><th>Pellet</th><th>Total</th></tr>'
    )
    return (COMPARE_TABLE_CSS + '<div style="overflow-x:auto;margin:2px 0 8px 0;"><table class="pwc"><thead>'
            + head + "</thead><tbody>" + "".join(body) + "</tbody></table></div>")

def render_structure_pair(pdb_content, file_format, panels):
    """The structure twice, side by side, each colored for one comparison. Rotating one rotates the other.

    panels: two dicts with title, note and peptides (start, end, color, label); only changed peptides are passed.
    """
    pdb_json = json.dumps(pdb_content)
    panels_json = json.dumps([
        {"peptides": [{"start": int(p["start"]), "end": int(p["end"]), "color": p["color"], "label": p["label"]}
                      for p in panel["peptides"]]}
        for panel in panels
    ])
    cells = "".join(
        f'<div class="cell"><div class="cap">{html.escape(panel["title"])} '
        f'<span>· {html.escape(panel["note"])}</span></div><div id="mol-{k}" class="mol"></div></div>'
        for k, panel in enumerate(panels)
    )
    return f"""
    <!DOCTYPE html>
    <html>
    <head>
        <script src="https://cdnjs.cloudflare.com/ajax/libs/jquery/3.6.0/jquery.min.js"></script>
        <script src="https://3Dmol.csb.pitt.edu/build/3Dmol-min.js"></script>
        <style>
            html, body {{
                margin: 0; padding: 0; background: #FFFFFF;
                font-family: Arial, Helvetica, sans-serif !important;
            }}
            .pair {{ display: flex; flex-direction: row; gap: 16px; width: 100%; }}
            .cell {{ flex: 1 1 0; min-width: 0; }}
            .cap {{
                font-size: 14px; font-weight: 600; color: #31333F; padding: 2px 2px 6px 2px;
                white-space: nowrap; overflow: hidden; text-overflow: ellipsis;
            }}
            .cap span {{ font-weight: 400; color: #6B6B6B; }}
            .mol {{ width: 100%; height: 440px; border: 1px solid #eee; position: relative; box-sizing: border-box; }}
            .tooltip {{
                position: absolute; background: rgba(0, 0, 0, 0.7); color: white; padding: 5px; border-radius: 4px;
                pointer-events: none; display: none; z-index: 100; font-size: 12px;
                font-family: Arial, Helvetica, sans-serif;
            }}
            @media (max-width: 620px) {{
                .pair {{ flex-direction: column; gap: 6px; }}
                .mol {{ height: 205px; }}
            }}
        </style>
    </head>
    <body>
    <div class="pair">{cells}</div>
    <div id="tooltip" class="tooltip"></div>
    <script>
        const pdbData = {pdb_json};
        const fileFormat = "{file_format}";
        const panels = {panels_json};
        const tooltip = document.getElementById('tooltip');

        function splitRange(start, end) {{
            let arr = [];
            for (let i = start; i <= end; i++) arr.push(i);
            return arr;
        }}

        const viewers = panels.map((panel, k) => {{
            const viewer = $3Dmol.createViewer("mol-" + k, {{ defaultcolors: $3Dmol.rasmolElementColors }});
            viewer.addModel(pdbData, fileFormat);
            viewer.setStyle({{}}, {{cartoon: {{color: 'white', opacity: 0.6}}}});
            panel.peptides.forEach(p => {{
                viewer.addStyle({{resi: splitRange(p.start, p.end)}}, {{cartoon: {{color: p.color, opacity: 1.0}}}});
            }});
            viewer.zoomTo();
            viewer.render();

            // Hover: residue number and the changed peptides of this comparison that cover it
            viewer.setHoverable({{}}, true, function(atom, v, event, container) {{
                if (!atom) return;
                const here = panel.peptides.filter(p => atom.resi >= p.start && atom.resi <= p.end);
                let text = 'Residue: ' + atom.resi;
                here.slice(0, 4).forEach(p => {{ text += '<br>' + p.label; }});
                tooltip.innerHTML = text;
                tooltip.style.display = 'block';
                tooltip.style.left = (event.x + 10) + 'px';
                tooltip.style.top = (event.y + 10) + 'px';
            }}, function() {{
                tooltip.style.display = 'none';
            }});
            return viewer;
        }});

        // The same view in both: rotating or zooming one structure moves the other
        if (viewers.length === 2 && typeof viewers[0].linkViewer === 'function') {{
            viewers[0].linkViewer(viewers[1]);
            viewers[1].linkViewer(viewers[0]);
        }}
    </script>
    </body>
    </html>
    """

@st.cache_data(show_spinner=True)
def download_structure(uniprot):
    uniprot = uniprot.strip().upper()
    headers = {"User-Agent": "Mozilla/5.0 (Streamlit App)"}
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"
    
    try:
        r = requests.get(api_url, headers=headers)
        if r.status_code != 200: return None, None, None, "API request failed"
        data = r.json()
    except:
        return None, None, None, "Invalid JSON response"

    if len(data) == 0: return None, None, None, "AlphaFold returned empty list"

    model_url, file_format = None, None
    for entry in data:
        if "modelUrl" in entry:
            model_url = entry["modelUrl"]
            file_format = "pdb"
            break
    if model_url is None:
        for entry in data:
            if "cifUrl" in entry:
                model_url = entry["cifUrl"]
                file_format = "cif"
                break

    if model_url is None: return None, None, None, "No modelUrl or cifUrl found"

    res = requests.get(model_url, headers=headers)
    if res.status_code != 200 or len(res.text) < 500:
        return None, model_url, file_format, "Failed to download structure"

    return res.text, model_url, file_format, None

# ============================================================
# NEW: INTERACTIVE COMBINED VIEWER (Structure + Volcano)
# ============================================================
def render_interactive_dashboard(pdb_content, file_format, peptides_df, fc_cutoff, p_cutoff, selected_condition):
    """
    Creates a single HTML/JS component linking 3Dmol.js (structure) and Plotly.js (volcano).
    """
    
    # 1. Prepare Peptide Data for JavaScript
    js_peptides = []
    
    # Normalize PDB content for JS injection (escape backticks)
    pdb_clean = json.dumps(pdb_content) 
    
    # Determine plot threshold line values for JS
    neg_log_p_thresh = float(-np.log10(max(p_cutoff, 1e-300)))

    # Direction of the x axis (positive = less PK-accessible)
    pos_label, neg_label = direction_labels(selected_condition)
    x_label = f"Log<sub>2</sub> ({selected_condition})<br>← more PK-accessible | less PK-accessible →"
    bottom_margin = 70
    if selected_condition == INTERACTION_CONDITION:
        x_label += "<br>(change with age, Q35 relative to WT)"
        bottom_margin = 88
    x_label_json = json.dumps(x_label)
    pos_label_json = json.dumps(pos_label[0].upper() + pos_label[1:])
    neg_label_json = json.dumps(neg_label[0].upper() + neg_label[1:])

    for i, row in peptides_df.iterrows():
        js_peptides.append({
            "index": i,
            "start": int(row["start"]),
            "end": int(row["end"]),
            "x": row["log2fc"],
            "y": row["neg_log_p"],
            "color": row["color"], # Significant gets color, others grey
            "seq": row["sequence"],
            "is_sig": row["is_significant"]
        })

    js_peptides_json = json.dumps(js_peptides)

    # 2. The HTML/JS Template
    html_code = f"""
    <!DOCTYPE html>
    <html>
    <head>
        <script src="https://cdnjs.cloudflare.com/ajax/libs/jquery/3.6.0/jquery.min.js"></script>
        <script src="https://3Dmol.csb.pitt.edu/build/3Dmol-min.js"></script>
        <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
        <style>
            /* Force Arial in the HTML Component */
            body, .tooltip, .js-plotly-plot {{
                font-family: Arial, Helvetica, sans-serif !important;
            }}
            .container {{
                display: flex;
                flex-direction: row;
                width: 100%;
                height: 600px;
                gap: 20px;
            }}
            #mol-container {{
                width: 60%;
                height: 100%;
                border: 1px solid #eee;
                position: relative;
            }}
            #plot-container {{
                width: 40%;
                height: 100%;
                border: 1px solid #eee;
            }}
            .tooltip {{
                position: absolute;
                background: rgba(0, 0, 0, 0.7);
                color: white;
                padding: 5px;
                border-radius: 4px;
                pointer-events: none;
                display: none;
                z-index: 100;
                font-size: 12px;
                font-family: Arial, Helvetica, sans-serif; /* Explicit Font */
            }}
        </style>
    </head>
    <body>

    <div class="container">
        <div id="mol-container"></div>
        <div id="plot-container"></div>
    </div>
    <div id="tooltip" class="tooltip"></div>

    <script>
        // --- DATA INJECTION ---
        const pdbData = {pdb_clean};
        const fileFormat = "{file_format}";
        const peptides = {js_peptides_json};
        const fcThresh = {fc_cutoff};
        const pThresh = {neg_log_p_thresh};
        const xLabel = {x_label_json};
        const posLabel = {pos_label_json};
        const negLabel = {neg_label_json};

        // --- 1. SETUP 3DMOL VIEWER ---
        const viewer = $3Dmol.createViewer("mol-container", {{
            defaultcolors: $3Dmol.rasmolElementColors
        }});
        
        viewer.addModel(pdbData, fileFormat);
        
        // Base Style: Transparent White Cartoon
        viewer.setStyle({{}}, {{cartoon: {{color: 'white', opacity: 0.6}}}});
        
        // Apply Peptide Colors ONLY for Significant Peptides
        peptides.forEach(p => {{
            if (p.is_sig) {{
                viewer.addStyle({{resi: splitRange(p.start, p.end)}}, {{cartoon: {{color: p.color, opacity: 1.0}}}});
            }}
        }});

        viewer.zoomTo();
        viewer.render();

        // Helper to handle range lists for 3Dmol
        function splitRange(start, end) {{
            let arr = [];
            for (let i = start; i <= end; i++) arr.push(i);
            return arr;
        }}

        // --- 2. SETUP PLOTLY VOLCANO ---
        const xVals = peptides.map(p => p.x);
        const yVals = peptides.map(p => p.y);
        const colors = peptides.map(p => p.color);
        const hoverText = peptides.map(p => {{
            const direction = p.x > 0 ? posLabel : (p.x < 0 ? negLabel : 'No change');
            const fold = Math.pow(2, Math.abs(p.x)).toFixed(1);
            return `Seq: ${{p.seq}}<br>Start: ${{p.start}}<br>End: ${{p.end}}<br>${{direction}} (${{fold}}-fold)`;
        }});

        const trace = {{
            x: xVals,
            y: yVals,
            mode: 'markers',
            type: 'scatter',
            text: hoverText,
            marker: {{
                size: 8,
                color: colors,
                line: {{color: 'black', width: 0.5}},
                opacity: 0.8
            }},
            hoverinfo: 'text+x+y'
        }};

        const layout = {{
            title: 'PK Accessibility',
            font: {{ family: 'Arial, Helvetica, sans-serif' }}, // Force Plotly Font
            hovermode: 'closest',
            margin: {{t: 40, l: 50, r: 20, b: {bottom_margin}}},
            xaxis: {{
                title: xLabel,
                zeroline: false  // Removes the default x=0 line
            }},
            yaxis: {{
                title: '-Log<sub>10</sub> (FDR)',
                rangemode: 'tozero' // Forces Y-axis to start at 0
            }},
            shapes: [
                // Vertical Line +FC
                {{
                    type: 'line', x0: fcThresh, x1: fcThresh, y0: 0, y1: 1, yref: 'paper',
                    line: {{color: 'grey', width: 1.5, dash: 'dash'}}
                }},
                // Vertical Line -FC
                {{
                    type: 'line', x0: -fcThresh, x1: -fcThresh, y0: 0, y1: 1, yref: 'paper',
                    line: {{color: 'grey', width: 1.5, dash: 'dash'}}
                }},
                // Horizontal Line P-val
                {{
                    type: 'line', x0: 0, x1: 1, xref: 'paper', y0: pThresh, y1: pThresh,
                    line: {{color: 'grey', width: 1.5, dash: 'dash'}}
                }}
            ]
        }};

        Plotly.newPlot('plot-container', [trace], layout);

        // --- 3. INTERACTION: PLOT -> STRUCTURE ---
        const plotDiv = document.getElementById('plot-container');

        plotDiv.on('plotly_hover', function(data){{
            const pt = data.points[0];
            const idx = pt.pointIndex; // Index in our peptides array
            const pep = peptides[idx];

            // Highlight in 3D
            // 1. Add a temporary highlight style (Thicker, brighter)
            viewer.addStyle({{resi: splitRange(pep.start, pep.end)}}, 
                {{cartoon: {{color: '#FFFF00', thickness: 1.0, opacity: 1.0}}}}
            );
            viewer.render();
        }});

        plotDiv.on('plotly_unhover', function(data){{
            // Reset Styles
            viewer.setStyle({{}}, {{cartoon: {{color: 'white', opacity: 0.6}}}});
            peptides.forEach(p => {{
                if(p.is_sig) {{
                    viewer.addStyle({{resi: splitRange(p.start, p.end)}}, {{cartoon: {{color: p.color, opacity: 1.0}}}});
                }}
            }});
            viewer.render();
        }});

        // --- 4. INTERACTION: STRUCTURE -> PLOT ---
        let lastHoveredIdx = -1;

        viewer.setHoverable({{}}, true, function(atom, viewer, event, container) {{
            if(!atom) return;
            
            // Find which peptide contains this residue
            let foundIdx = -1;
            for(let i=0; i<peptides.length; i++) {{
                if(atom.resi >= peptides[i].start && atom.resi <= peptides[i].end) {{
                    foundIdx = i;
                    break;
                }}
            }}

            if (foundIdx !== -1 && foundIdx !== lastHoveredIdx) {{
                lastHoveredIdx = foundIdx;
                
                // Highlight Plot Point
                const newColors = [...colors];
                const newSizes = Array(peptides.length).fill(8);
                
                newColors[foundIdx] = '#FFFF00'; // Yellow highlight
                newSizes[foundIdx] = 18;         // Bigger size

                Plotly.restyle('plot-container', {{
                    'marker.color': [newColors],
                    'marker.size': [newSizes],
                    'marker.line.width': [Array(peptides.length).fill(0.5).map((v, i) => i === foundIdx ? 2 : 0.5)]
                }});
                
                // Show custom tooltip on structure
                const tooltip = document.getElementById('tooltip');
                tooltip.style.display = 'block';
                tooltip.style.left = event.x + 'px';
                tooltip.style.top = event.y + 'px';
                tooltip.innerHTML = 'Residue: ' + atom.resi + '<br>Seq: ' + peptides[foundIdx].seq;
            }}
        }}, function(atom, viewer, event, container) {{
            // On Leave
            if (lastHoveredIdx !== -1) {{
                // Reset Plot
                Plotly.restyle('plot-container', {{
                    'marker.color': [colors],
                    'marker.size': [Array(peptides.length).fill(8)],
                    'marker.line.width': [Array(peptides.length).fill(0.5)]
                }});
                lastHoveredIdx = -1;
                document.getElementById('tooltip').style.display = 'none';
            }}
        }});

    </script>
    </body>
    </html>
    """
    return html_code

# ============================================================
# PN machinery: the structural models of the study, colored with the data
# ============================================================
# The files in complexes/ are prepared from the PDB entries named in the manuscript: a backbone trace of
# every chain with its secondary structure, what each chain is, and for every C. elegans subunit the map
# from its residue numbers to the residues of the human structure (pairwise global alignment, BLOSUM62,
# with the author numbering of each chain corrected to the UniProt numbering).
COMPLEX_DIR = "complexes"
COMPLEX_GROUPS = ["HSP90", "TRiC", "26S proteasome", "Ribosome"]
PK_BOTH_COLOR = "#4D4D4D"      # residues covered by changed peptides of both directions
COMPLEX_TINT_SOFTEN = 0.45     # chain tints are mixed with this share of white in the viewer and its legend

def complex_signature():
    """Size and modification time of the index of the complex files (the cached files are tied to it)."""
    try:
        info = os.stat(os.path.join(COMPLEX_DIR, "index.json"))
        return (info.st_size, int(info.st_mtime))
    except OSError:
        return None

@st.cache_data(show_spinner=False)
def load_complex_index(signature):
    try:
        with open(os.path.join(COMPLEX_DIR, "index.json"), encoding="utf-8") as handle:
            return json.load(handle)["complexes"]
    except (OSError, ValueError, KeyError):
        return []

@st.cache_data(show_spinner=False, max_entries=4)
def load_complex(pdb_id, signature):
    """One complex: the text that the viewer reads, and a light table of its chains for the counts."""
    with gzip.open(os.path.join(COMPLEX_DIR, f"{pdb_id}.json.gz"), "rb") as handle:
        text = handle.read().decode("utf-8")
    chains = []
    for chain in json.loads(text)["chains"]:
        chains.append({
            "id": chain["id"], "kind": chain["kind"], "human": chain.get("human", ""), "label": chain.get("label", ""),
            "role": chain.get("role", ""), "module": chain.get("module", ""), "copy": chain.get("copy", ""),
            "n": len(chain["resi"]), "worm": chain.get("worm", []), "legend": chain.get("legend", ""),
            "color": chain.get("color", "#CCCCCC"),
        })
    return text, chains

@st.cache_data(show_spinner=False)
def load_orthologs(signature):
    try:
        with open(os.path.join(COMPLEX_DIR, "orthologs.json"), encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, ValueError):
        return {"pairs": [], "alignments": {}}

def residue_change(peps, avg_col, length):
    """Per residue of one protein: direction (1 less, 2 more, 3 both), largest log2 change and its peptide type.

    peps: quantified peptides of the protein in one comparison, with the column is_sig; only changed peptides count.
    """
    direction = np.zeros(length + 2, dtype=np.int8)
    value = np.zeros(length + 2, dtype=float)
    semi = np.zeros(length + 2, dtype=bool)
    changed = peps[peps["is_sig"]]
    for start, end, fc, ptype in zip(changed["Start position"], changed["End position"], changed[avg_col], changed["Peptide type"]):
        if pd.isna(start) or pd.isna(end):
            continue
        a, b = max(int(start), 1), min(int(end), length)
        if b < a:
            continue
        direction[a:b + 1] |= 1 if fc > 0 else 2
        larger = np.abs(value[a:b + 1]) < abs(float(fc))
        value[a:b + 1][larger] = float(fc)
        semi[a:b + 1][larger] = str(ptype) != "full"
    return direction, value, semi

def alignment_text(pair, worm_name, human_name, width=60):
    """Pairwise alignment of a C. elegans protein and its human orthologue as text, with residue numbers."""
    worm_seq, human_seq = pair["worm_seq"], pair["human_seq"]
    top, bottom = [], []
    wi = hi = 1
    for w0, h0, n in pair["seg"]:
        only_worm, only_human = worm_seq[wi - 1:w0 - 1], human_seq[hi - 1:h0 - 1]
        top.append(only_worm + "-" * len(only_human))
        bottom.append("-" * len(only_worm) + only_human)
        top.append(worm_seq[w0 - 1:w0 - 1 + n])
        bottom.append(human_seq[h0 - 1:h0 - 1 + n])
        wi, hi = w0 + n, h0 + n
    only_worm, only_human = worm_seq[wi - 1:], human_seq[hi - 1:]
    top.append(only_worm + "-" * len(only_human))
    bottom.append("-" * len(only_worm) + only_human)
    top, bottom = "".join(top), "".join(bottom)
    pad = max(len(worm_name), len(human_name))
    lines = []
    wi = hi = 0
    for i in range(0, len(top), width):
        a, b = top[i:i + width], bottom[i:i + width]
        match = "".join("|" if (x == y and x != "-") else " " for x, y in zip(a, b))
        w_first = wi + 1 if a.replace("-", "") else wi
        h_first = hi + 1 if b.replace("-", "") else hi
        wi += len(a.replace("-", ""))
        hi += len(b.replace("-", ""))
        lines.append(f"{worm_name:<{pad}} {w_first:>5} {a} {wi}")
        lines.append(f"{'':<{pad}} {'':>5} {match}")
        lines.append(f"{human_name:<{pad}} {h_first:>5} {b} {hi}")
        lines.append("")
    return "\n".join(lines)

def open_protein_on_search(accession):
    """Button of the PN Machinery page: show one subunit on the Search page (the comparison stays the same)."""
    st.session_state["search_term"] = accession
    remember_choice("search_term", accession)
    st.session_state["nav_page"] = "Search"

COMPLEX_VIEWER_HTML = """
<!DOCTYPE html>
<html>
<head>
    <script src="https://cdnjs.cloudflare.com/ajax/libs/jquery/3.6.0/jquery.min.js"></script>
    <script src="https://3Dmol.csb.pitt.edu/build/3Dmol-min.js"></script>
    <style>
        html, body { margin: 0; padding: 0; background: #FFFFFF; font-family: Arial, Helvetica, sans-serif !important; }
        #mol { width: 100%; height: __HEIGHT__px; border: 1px solid #eee; position: relative; box-sizing: border-box; }
        #bar { position: absolute; top: 8px; left: 8px; z-index: 50; display: flex; gap: 6px; flex-wrap: wrap; }
        #bar button {
            font-family: Arial, Helvetica, sans-serif; font-size: 12px; color: #31333F; background: rgba(255, 255, 255, 0.92);
            border: 1px solid #D0D0D0; border-radius: 6px; padding: 4px 9px; cursor: pointer;
        }
        #bar button:hover { border-color: #006064; color: #006064; }
        #note { position: absolute; bottom: 8px; left: 10px; z-index: 50; font-size: 12px; color: #6B6B6B; pointer-events: none; }
        .tooltip {
            position: absolute; background: rgba(0, 0, 0, 0.75); color: white; padding: 5px 7px; border-radius: 4px;
            pointer-events: none; display: none; z-index: 100; font-size: 12px; line-height: 1.35; max-width: 320px;
            font-family: Arial, Helvetica, sans-serif;
        }
    </style>
</head>
<body>
<div id="mol">
    <div id="bar">
        <button id="b-style" type="button"></button>
        <button id="b-rna" type="button" style="display:none"></button>
        <button id="b-reset" type="button">Reset view</button>
    </div>
    <div id="note"></div>
</div>
<div id="tooltip" class="tooltip"></div>
<script>
    const DATA = __STRUCTURE__;        // chains with their backbone trace
    const INFO = __INFO__;             // per chain: name, C. elegans numbering and changed peptides
    const PAINT = __PAINT__;           // per chain: [[color, [residue numbers]], ...]
    const VIEW = __VIEW__;             // camera of the figure in the study, or null
    let mode = "__STYLE__";            // "cartoon" or "beads"
    let showRna = true;
    const ZOOM = __ZOOM__;             // extra zoom of the opening view
    const MARK = __MARK__;             // radius of the sphere that marks a changed residue on the cartoon (0: none)
    const hasRna = DATA.chains.some(c => c.kind !== "protein");

    // Chain tints are drawn pale so that the peptide colors stand out
    function soften(hex, f) {
        const n = parseInt(hex.slice(1), 16);
        const mix = v => Math.round(v + (255 - v) * f);
        const r = mix((n >> 16) & 255), g = mix((n >> 8) & 255), b = mix(n & 255);
        return "#" + ((1 << 24) | (r << 16) | (g << 8) | b).toString(16).slice(1);
    }
    DATA.chains.forEach(c => { if (c.kind === "protein") c.color = soften(c.color, __SOFTEN__); });

    const viewer = $3Dmol.createViewer("mol", { backgroundColor: "white" });
    const model = viewer.addModel();
    const atoms = [];
    const indexOf = {};                // chain id -> residue number -> index in the chain
    let serial = 0;
    DATA.chains.forEach(c => {
        const idx = {};
        for (let i = 0; i < c.resi.length; i++) {
            idx[c.resi[i]] = i;
            const base = { chain: c.id, resi: c.resi[i], hetflag: false, bonds: [], bondOrder: [], properties: {}, b: 0 };
            if (c.kind === "protein") {
                atoms.push(Object.assign({ elem: "C", atom: "CA", resn: "ALA", x: c.ca[3 * i] / 10, y: c.ca[3 * i + 1] / 10,
                                           z: c.ca[3 * i + 2] / 10, ss: c.ss[i], serial: serial++ }, base));
                if (c.o[3 * i] !== -99999) {
                    atoms.push(Object.assign({ elem: "O", atom: "O", resn: "ALA", x: c.o[3 * i] / 10, y: c.o[3 * i + 1] / 10,
                                               z: c.o[3 * i + 2] / 10, ss: c.ss[i], serial: serial++ }, base));
                }
            } else {
                atoms.push(Object.assign({ elem: "P", atom: "P", resn: "A", x: c.ca[3 * i] / 10, y: c.ca[3 * i + 1] / 10,
                                           z: c.ca[3 * i + 2] / 10, ss: "c", serial: serial++ }, base));
            }
        }
        indexOf[c.id] = idx;
    });
    model.addAtoms(atoms);

    function applyStyle() {
        viewer.setStyle({}, {});
        DATA.chains.forEach(c => {
            if (c.kind === "protein") {
                if (mode === "cartoon") viewer.setStyle({ chain: c.id }, { cartoon: { color: c.color } });
                else viewer.setStyle({ chain: c.id, atom: "CA" }, { sphere: { color: c.color, radius: 2.7 } });
            } else if (showRna) {
                // RNA: a thin backbone tube through the phosphates in the cartoon, a bead per nucleotide in the bead view
                if (mode === "cartoon") viewer.setStyle({ chain: c.id }, { cartoon: { color: c.color, style: "trace", thickness: 0.9 } });
                else viewer.setStyle({ chain: c.id }, { sphere: { color: c.color, radius: 2.5 } });
            }
        });
        Object.keys(PAINT).forEach(id => {
            PAINT[id].forEach(group => {
                if (mode === "cartoon") {
                    viewer.setStyle({ chain: id, resi: group[1] }, { cartoon: { color: group[0] } });
                    if (MARK > 0) viewer.addStyle({ chain: id, resi: group[1], atom: "CA" }, { sphere: { color: group[0], radius: MARK } });
                } else {
                    viewer.setStyle({ chain: id, resi: group[1], atom: "CA" }, { sphere: { color: group[0], radius: 3.1 } });
                }
            });
        });
        document.getElementById("b-style").textContent = mode === "cartoon" ? "Show as beads" : "Show as cartoon";
        const rnaButton = document.getElementById("b-rna");
        rnaButton.style.display = hasRna ? "" : "none";
        rnaButton.textContent = showRna ? "Hide RNA" : "Show RNA";
        viewer.render();
    }

    // Orientation of the figure in the study (a ChimeraX camera matrix: columns are the camera axes)
    function figureView() {
        viewer.zoomTo();
        viewer.zoom(0.93);                                    // a small margin around the complex
        const box = document.getElementById("mol");
        if (ZOOM > 1 && box.clientWidth > 1.35 * box.clientHeight) viewer.zoom(ZOOM);     // long complexes in a wide window
        else if (box.clientWidth < 0.95 * box.clientHeight) viewer.zoom(Math.max(0.5, box.clientWidth / box.clientHeight));   // narrow window: keep the whole complex in view
        if (VIEW) {
            const m = [[VIEW[0], VIEW[4], VIEW[8]], [VIEW[1], VIEW[5], VIEW[9]], [VIEW[2], VIEW[6], VIEW[10]]];   // transpose
            const tr = m[0][0] + m[1][1] + m[2][2];
            let qw, qx, qy, qz;
            if (tr > 0) {
                const s = Math.sqrt(tr + 1.0) * 2; qw = 0.25 * s;
                qx = (m[2][1] - m[1][2]) / s; qy = (m[0][2] - m[2][0]) / s; qz = (m[1][0] - m[0][1]) / s;
            } else if (m[0][0] > m[1][1] && m[0][0] > m[2][2]) {
                const s = Math.sqrt(1.0 + m[0][0] - m[1][1] - m[2][2]) * 2; qw = (m[2][1] - m[1][2]) / s;
                qx = 0.25 * s; qy = (m[0][1] + m[1][0]) / s; qz = (m[0][2] + m[2][0]) / s;
            } else if (m[1][1] > m[2][2]) {
                const s = Math.sqrt(1.0 + m[1][1] - m[0][0] - m[2][2]) * 2; qw = (m[0][2] - m[2][0]) / s;
                qx = (m[0][1] + m[1][0]) / s; qy = 0.25 * s; qz = (m[1][2] + m[2][1]) / s;
            } else {
                const s = Math.sqrt(1.0 + m[2][2] - m[0][0] - m[1][1]) * 2; qw = (m[1][0] - m[0][1]) / s;
                qx = (m[0][2] + m[2][0]) / s; qy = (m[1][2] + m[2][1]) / s; qz = 0.25 * s;
            }
            const v = viewer.getView();
            v[4] = qx; v[5] = qy; v[6] = qz; v[7] = qw;
            viewer.setView(v);
        }
        viewer.render();
    }

    document.getElementById("b-style").addEventListener("click", () => { mode = mode === "cartoon" ? "beads" : "cartoon"; applyStyle(); });
    document.getElementById("b-rna").addEventListener("click", () => { showRna = !showRna; applyStyle(); });
    document.getElementById("b-reset").addEventListener("click", figureView);

    // Hover: which subunit, which residue (human structure and C. elegans numbering) and the changed peptides there
    const tooltip = document.getElementById("tooltip");
    function wormPosition(seg, resi) {
        for (let k = 0; k < seg.length; k++) {
            const s = seg[k];
            if (resi >= s[0] && resi < s[0] + s[2]) return s[1] + (resi - s[0]);
        }
        return null;
    }
    viewer.setHoverable({ atom: "CA" }, true, function(atom, v, event, container) {
        if (!atom) return;
        const info = INFO[atom.chain] || {};
        let text = "<b>" + (info.t || ("chain " + atom.chain)) + "</b><br>residue " + atom.resi + " of the structure";
        (info.w || []).forEach(sub => {                        // sub: [C. elegans name, numbering, changed peptides]
            const w = wormPosition(sub[1], atom.resi);
            if (w === null) return;
            text += "<br>" + sub[0] + " residue " + w;
            sub[2].filter(p => w >= p[0] && w <= p[1]).slice(0, 4).forEach(p => { text += "<br>" + p[2]; });
        });
        tooltip.innerHTML = text;
        tooltip.style.display = "block";
        tooltip.style.left = (event.x + 12) + "px";
        tooltip.style.top = (event.y + 12) + "px";
    }, function() {
        tooltip.style.display = "none";
    });
    applyStyle();
    figureView();
    document.getElementById("note").textContent = __NOTE__;

    window.COMPLEX_READY = { atoms: atoms.length, painted: Object.keys(PAINT).length };
</script>
</body>
</html>
"""

def soften_color(color, fraction=COMPLEX_TINT_SOFTEN):
    """A chain color mixed with white, as the viewer draws it (the legend uses the same colors)."""
    r, g, b = (int(color[i:i + 2], 16) for i in (1, 3, 5))
    return "#{:02x}{:02x}{:02x}".format(*(round(v + (255 - v) * fraction) for v in (r, g, b)))

def render_complex_viewer(structure_text, chain_info, paint, style, view, height=620, mark=0.0, note="", zoom=1.0):
    """HTML of the 3D viewer of one complex (text template; the structure is passed as it is stored)."""
    return (COMPLEX_VIEWER_HTML
            .replace("__HEIGHT__", str(int(height)))
            .replace("__STRUCTURE__", structure_text)
            .replace("__INFO__", json.dumps(chain_info, separators=(",", ":")))
            .replace("__PAINT__", json.dumps(paint, separators=(",", ":")))
            .replace("__VIEW__", json.dumps(view) if view else "null")
            .replace("__SOFTEN__", str(COMPLEX_TINT_SOFTEN))
            .replace("__MARK__", str(float(mark)))
            .replace("__ZOOM__", str(float(zoom)))
            .replace("__NOTE__", json.dumps(note))
            .replace("__STYLE__", "beads" if style == "beads" else "cartoon"))

# ---------------------------------------------------------------------------------------------------------
# View "As in Figure 2": the recipe of the ChimeraX command files of Figure 2, drawn live by the Mol* viewer.
# HSP90, TRiC and the proteasome: ribbon inside a molecular surface, both 85% transparent and tinted by chain,
# with opaque patches for the changed peptides. Ribosome: all atoms, colored by subunit, patches on the atoms,
# Every machine is lit flat with thin black outlines and no shading, as the ChimeraX pictures of Figure 2 ("lighting flat").
# The coordinates are fetched from the RCSB PDB by the visitor's browser.
# ---------------------------------------------------------------------------------------------------------
MOLSTAR_VERSION = "5.14.0"
MOLSTAR_CDN = f"https://cdn.jsdelivr.net/npm/molstar@{MOLSTAR_VERSION}/build/viewer"
PDB_FILE_URL = "https://models.rcsb.org/{pdb}.bcif"
VIEW_FIGURE = "As in Figure 2"
VIEW_RIBBON = "Ribbons (fast)"
FIGURE_GHOST_OPACITY = 0.15        # "transparency #1 85 target cs"
FIGURE_GHOST_OPACITY_MACHINE = {"26S proteasome": 0.08}   # 33 chains of overlapping layers add up to much stronger colors than the figure shows
FIGURE_SURFACE_DETAIL_LIMIT = 6000  # protein residues; larger models get the faster Gaussian surface
FIGURE_FIT = {"HSP90": 0.9, "TRiC": 0.9, "26S proteasome": 1.0, "Ribosome": 0.8}     # share of the bounding sphere that fills the view
# Chain colors of the figure files, by legend entry (entries that are not listed keep the color of the data file)
FIGURE_COLORS = {
    "β-tubulin (substrate)": "#000000", "CCT8": "#9370DB", "CCT7": "#4682B4", "CCT5": "#E2725B", "CCT2": "#66BB6A",
    "CCT4": "#EEDD82", "CCT1": "#808080", "CCT3": "#DB7093", "CCT6": "#FCCDE5",
    "RP lid": "#7F8C8D", "RP base": "#6C8EA4", "RP AAA+ motor": "#E67E22", "CP α ring": "#66BB6A", "CP β ring": "#F8C291",
    "substrate": "#FF0000",
    "60S proteins": "#FFFFFF", "rRNA": "#FFFFFF", "tRNA and mRNA": "#FFFFFF",
    # lightblue and pink at 30% and 10% transparency in flat light, as they come out in Figure 2I
    "40S proteins": "#DCEFF4", "collision interface": "#F8E0EC",
}

def residue_ranges(residues):
    """Residue numbers -> list of (first, last) of every run of consecutive numbers."""
    runs = []
    for number in sorted(set(int(r) for r in residues)):
        if runs and number == runs[-1][1] + 1:
            runs[-1][1] = number
        else:
            runs.append([number, number])
    return [(first, last) for first, last in runs]

def figure_scene(pdb_id, chains, paint, style, tooltip_tables, n_residues, ghost_opacity=FIGURE_GHOST_OPACITY):
    """Scene of one model for the Mol* viewer (MolViewSpec tree).

    chains: [{id, kind, color, legend}]; paint: {chain: [[color, [residue numbers]], ...]};
    tooltip_tables: lists of hover rows; every table adds a line to the hover text (within a table the first row
    that matches a residue is shown, so a table must not hold two rows for one residue);
    style: "beads" draws all atoms (ribosome), anything else the transparent surface with the ribbon inside.
    """
    def chain_list(ids):
        return [{"auth_asym_id": chain_id} for chain_id in ids]

    def tints(some_chains):
        by_color = {}
        for chain in some_chains:
            by_color.setdefault(chain["color"], []).append(chain["id"])
        return [{"kind": "color", "params": {"color": color, "selector": chain_list(ids)}} for color, ids in by_color.items()]

    patches = {}           # color -> residue ranges of the changed peptides
    for chain_id, groups in paint.items():
        for color, residues in groups:
            for first, last in residue_ranges(residues):
                patches.setdefault(color, []).append({"auth_asym_id": chain_id, "beg_auth_seq_id": first, "end_auth_seq_id": last})
    patch_colors = [{"kind": "color", "params": {"color": color, "selector": ranges}} for color, ranges in patches.items()]
    all_patches = [r for ranges in patches.values() for r in ranges]

    parts = []
    if style == "beads":
        parts.append({"kind": "component", "params": {"selector": chain_list([c["id"] for c in chains])}, "children": [
            {"kind": "representation", "params": {"type": "spacefill"}, "children": tints(chains) + patch_colors}]})
    else:
        surface = {"type": "surface", "surface_type": "molecular" if n_residues < FIGURE_SURFACE_DETAIL_LIMIT else "gaussian"}
        solid = [c for c in chains if c["legend"] == "substrate"]              # Figure 2F: the substrate as red spheres
        ghost = [c for c in chains if c["legend"] != "substrate" and c["kind"] == "protein"]
        rna = [c for c in chains if c["legend"] != "substrate" and c["kind"] != "protein"]
        if ghost:
            veil = tints(ghost) + [{"kind": "opacity", "params": {"opacity": ghost_opacity}}]
            parts.append({"kind": "component", "params": {"selector": chain_list([c["id"] for c in ghost])}, "children": [
                {"kind": "representation", "params": {"type": "cartoon"}, "children": veil},
                {"kind": "representation", "params": dict(surface), "children": veil}]})
        if rna:
            parts.append({"kind": "component", "params": {"selector": chain_list([c["id"] for c in rna])}, "children": [
                {"kind": "representation", "params": {"type": "cartoon"},
                 "children": tints(rna) + [{"kind": "opacity", "params": {"opacity": 0.5}}]}]})
        if solid:
            parts.append({"kind": "component", "params": {"selector": chain_list([c["id"] for c in solid])}, "children": [
                {"kind": "representation", "params": {"type": "spacefill"}, "children": tints(solid)}]})
        if all_patches:
            # opaque surface of the changed peptides (a ribbon inside it would not be seen, and would draw
            # dashed links between the pieces of a chain)
            parts.append({"kind": "component", "params": {"selector": all_patches}, "children": [
                {"kind": "representation", "params": dict(surface), "children": patch_colors}]})
    for rows in tooltip_tables:
        if not rows:
            continue
        table = base64.b64encode(json.dumps(rows, separators=(",", ":")).encode("utf-8")).decode("ascii")
        parts.append({"kind": "tooltip_from_uri", "params": {
            "uri": "data:application/json;base64," + table, "format": "json", "schema": "all_atomic", "field_name": "tooltip"}})
    return {"metadata": {"version": "1.4", "timestamp": "2026-12-17T00:00:00Z"}, "root": {"kind": "root", "children": [
        {"kind": "download", "params": {"url": PDB_FILE_URL.format(pdb=pdb_id.upper())}, "children": [
            {"kind": "parse", "params": {"format": "bcif"}, "children": [
                {"kind": "structure", "params": {"type": "model"}, "children": parts}]}]},
        {"kind": "canvas", "params": {"background_color": "white"}},
    ]}}

FIGURE_VIEWER_HTML = """<!DOCTYPE html><html><head><meta charset="utf-8">
<link rel="stylesheet" href="__CDN__/molstar.css">
<style>
  html, body { margin: 0; height: 100%; font-family: Arial, Helvetica, sans-serif; }
  #wrap { position: relative; width: 100%; height: __HEIGHT__px; border-top: 1px solid #eee; border-left: 1px solid #eee; box-sizing: border-box; overflow: hidden; }
  #app { position: absolute; left: 0; top: 0; right: 0; bottom: 0; }
  #bar { position: absolute; left: 8px; top: 8px; z-index: 30; }
  #bar button { font-size: 12px; padding: 3px 9px; margin-right: 6px; background: #fff; border: 1px solid #bbb; border-radius: 4px; cursor: pointer; color: #333; }
  #note { position: absolute; left: 10px; bottom: 8px; z-index: 30; font-size: 11px; color: #555; }
  #status { position: absolute; left: 10%; right: 10%; top: 44%; z-index: 30; text-align: center; font-size: 14px; color: #666; }
  /* the viewer's own buttons and snapshot bar are not needed here */
  .msp-viewport-controls, .msp-viewport-top-left-controls, .msp-animation-viewport-controls { display: none !important; }
  .msp-plugin .msp-layout-standard { border: none !important; }
</style></head><body>
<div id="wrap"><div id="app"></div>
  <div id="bar"><button id="b-reset">Reset view</button><button id="b-hover" style="display:none" type="button"></button></div>
  <div id="status">Loading the structure from the RCSB PDB…</div><div id="note"></div></div>
<script src="__CDN__/molstar.js"></script>
<script>
const SCENE = __SCENE__;
const VIEW = __VIEW__;             // camera of the figure (ChimeraX "view matrix camera"), or null
const FIT = __FIT__;               // share of the bounding sphere that fills the view
const LOOK = __LOOK__;             // "atoms": flat light with outlines, as Figure 2 (ChimeraX "lighting flat")
const GHOST = __GHOST__;           // true: faint surfaces over the structure (they would catch the pointer before the patches under them)
const statusBox = document.getElementById("status");
function fail(message) { statusBox.style.display = "block"; statusBox.textContent = message; window.COMPLEX_FAILED = message; }
(async () => {
  if (typeof molstar === "undefined") { fail("The structure viewer could not be loaded. Choose the Ribbons view above."); return; }
  const started = performance.now();
  const viewer = await molstar.Viewer.create("app", { layoutIsExpanded: false, layoutShowControls: false, layoutShowRemoteState: false,
      layoutShowSequence: false, layoutShowLog: false, layoutShowLeftPanel: false, viewportShowExpand: false, viewportShowSelectionMode: false,
      viewportShowAnimation: false, viewportShowTrajectoryControls: false, viewportShowSettings: false, viewportShowScreenshotControls: false,
      viewportShowControls: false, viewportShowReset: false, viewportShowToggleFullscreen: false, viewportFocusBehavior: "disabled",
      volumeStreamingDisabled: true, viewportBackgroundColor: "white" });
  const plugin = viewer.plugin;
  if (!plugin.canvas3d) { fail("This browser cannot draw 3D graphics (WebGL). Choose the Ribbons view above."); return; }
  // No axes in the corner. Hovering reaches only parts that are at least half opaque (the patches of the changed peptides), so that the
  // faint surfaces in front of a patch do not take the pointer; the button below lets the faint surfaces be hovered too (subunit names).
  const PICK_PEPTIDES = GHOST ? 0.5 : 0.05, PICK_SUBUNITS = 0.05;
  plugin.canvas3d.setProps({ camera: { helper: { axes: { name: "off", params: {} } } }, renderer: { pickingAlphaThreshold: PICK_PEPTIDES } });
  try {
    await viewer.loadMvsData(JSON.stringify(SCENE), "mvsj", { replaceExisting: true });
  } catch (error) {
    fail("The structure could not be loaded from the RCSB PDB. Choose the Ribbons view above, or try again later.");
    return;
  }
  const canvas = plugin.canvas3d;
  canvas.setProps({ camera: { helper: { axes: { name: "off", params: {} } } }, renderer: { pickingAlphaThreshold: PICK_PEPTIDES } });   // again: a scene can reset them
  if (GHOST) {
    const hoverButton = document.getElementById("b-hover");
    let overPeptides = true;
    const showHoverMode = () => {
      hoverButton.textContent = overPeptides ? "Hover: changed peptides" : "Hover: subunits";
      hoverButton.title = overPeptides ? "Hovering reaches the colored patches: subunit and changed peptide. Click to hover over the whole structure instead."
                                       : "Hovering reaches the whole structure and names the subunit; patches may be hidden behind it. Click to hover over the patches.";
    };
    hoverButton.style.display = "inline-block";
    hoverButton.onclick = () => {
      overPeptides = !overPeptides;
      canvas.setProps({ renderer: { pickingAlphaThreshold: overPeptides ? PICK_PEPTIDES : PICK_SUBUNITS } });
      showHoverMode();
    };
    showHoverMode();
  }
  if (LOOK === "atoms") {
    // Flat light (no lamp, full ambient), black outlines and no shading of crevices: the colors come out as chosen
    canvas.setProps({
      renderer: { ambientIntensity: 1.0, light: [{ inclination: 150, azimuth: 320, color: 0xFFFFFF, intensity: 0.0 }] },
      postprocessing: { outline: { name: "on", params: { scale: 1, threshold: 0.33, color: 0x000000, includeTransparent: true } },
                        occlusion: { name: "off", params: {} } } });
  }
  function figureView(durationMs) {
    const sphere = canvas.boundingSphereVisible && canvas.boundingSphereVisible.radius > 1 ? canvas.boundingSphereVisible : canvas.boundingSphere;
    if (!sphere || !(sphere.radius > 1)) return false;
    // In a narrow window the complex must also fit across: the view shows the bounding sphere times the width-to-height ratio.
    const box = document.getElementById("wrap");
    const aspect = box.clientWidth / Math.max(box.clientHeight, 1);
    const radius = Math.max(sphere.radius * Math.max(FIT, Math.min(1.7, 1.0 / aspect)), 0.01);
    const state = canvas.camera.getFocus(sphere.center, radius);
    if (VIEW) {
      // Columns of the matrix are the camera's x, y and z axes; the camera looks against its z axis.
      const distance = canvas.camera.getTargetDistance(radius);
      state.position = [sphere.center[0] + VIEW[2] * distance, sphere.center[1] + VIEW[6] * distance, sphere.center[2] + VIEW[10] * distance];
      state.up = [VIEW[1], VIEW[5], VIEW[9]];
    }
    canvas.camera.setState(state, durationMs);
    return true;
  }
  let tries = 0;
  while (!figureView(0) && tries++ < 150) await new Promise(resolve => setTimeout(resolve, 100));
  await new Promise(resolve => setTimeout(resolve, 400));
  figureView(0);                                         // once more, after the viewer's own camera reset
  document.getElementById("b-reset").onclick = () => figureView(250);
  document.getElementById("note").textContent = __NOTE__;
  statusBox.style.display = "none";
  window.COMPLEX_READY = { viewer: "molstar", ms: Math.round(performance.now() - started), radius: Math.round(canvas.boundingSphere.radius) };
})().catch(error => fail("The structure viewer stopped. Choose the Ribbons view above."));
</script></body></html>"""

def render_figure_viewer(scene, view, note, fit, height=620, look="surface", ghost=False):
    """HTML of the Figure 2 view of one model; look "atoms" draws flat with outlines (all machines of Figure 2).
    ghost: the scene has faint surfaces over the structure, so hovering is limited to the patches unless the visitor switches it."""
    return (FIGURE_VIEWER_HTML
            .replace("__CDN__", MOLSTAR_CDN)
            .replace("__HEIGHT__", str(int(height)))
            .replace("__SCENE__", json.dumps(scene, separators=(",", ":")).replace("</", "<\\/"))
            .replace("__VIEW__", json.dumps(view) if view else "null")
            .replace("__FIT__", str(float(fit)))
            .replace("__LOOK__", json.dumps(look))
            .replace("__GHOST__", "true" if ghost else "false")
            .replace("__NOTE__", json.dumps(note)))
# ============================================================
# Tutorial helpers
# ============================================================
TUTORIAL_DIR = "tutorial"                      # screenshots of the Search page, stored at twice their display size
TUTORIAL_GENE = "DAF-21"
TUTORIAL_CONDITION = "wt day9/wt day1"
TUTORIAL_CONDITION_2 = "Q35 day9/wt day1"

def open_example(gene, condition):
    """Button of the tutorial: show a protein and comparison on the Search page."""
    st.session_state["search_term"] = gene
    if condition in conditions:
        st.session_state["condition_select"] = condition
    st.session_state["nav_page"] = "Search"

def tutorial_image(name):
    """Show one tutorial screenshot at its real size (it shrinks to fit a narrow window)."""
    path = os.path.join(TUTORIAL_DIR, name)
    if not os.path.exists(path):
        return
    with Image.open(path) as shot:
        width = shot.width // 2
    st.image(path, width=width)

# ============================================================
# Shared parts of the Search and Compare pages
# ============================================================
def sidebar_inputs(page):
    """Sidebar of the Search, Compare and PN Machinery pages.

    Returns the query, the selected comparison (Search page only, otherwise None), the two cutoffs and the
    color mode. The protein and the settings stay the same when the user moves between the two pages.
    """
    with st.sidebar:
        st.header("Search Parameters")

        # 1. Search Box (default UNC-54); the PN Machinery page shows whole machines and has none
        query = None
        if page != "PN Machinery":
            keep_choice("search_term", "UNC-54")
            query = st.text_input("Search gene or UniProt ID:", key="search_term")
            st.write("")

        # 2. Comparison (the Compare page shows several, chosen on the page itself)
        selected_condition = None
        if page in ("Search", "PN Machinery"):
            keep_choice("condition_select", conditions[0], valid=conditions)
            selected_condition = st.selectbox("Stress condition:", conditions, key="condition_select")
        else:
            st.caption("This page shows all stress conditions. Choose which ones at the top of the page.")

        # 3. Rest of controls
        with st.expander("Filter Settings", expanded=True):
            fc_cutoff = st.number_input(r"Fold-change cutoff (|Log$_2$|):", value=1.0, min_value=0.0, step=0.1)
            p_cutoff = st.number_input("AdjPval cutoff:", value=0.05, min_value=0.0, max_value=1.0, step=0.01)

        with st.expander("Visualization Settings"):
            color_mode = st.selectbox("Peptide color mode:", [COLOR_MODE_DIRECTION, COLOR_MODE_HEATMAP, COLOR_MODE_TYPE])

    if query is not None:
        remember_choice("search_term", query)
    if selected_condition is not None:
        remember_choice("condition_select", selected_condition)
    return query, selected_condition, fc_cutoff, p_cutoff, color_mode

def find_protein(query):
    """The protein a query names: an exact gene or UniProt match, otherwise the first protein that contains the query.

    Returns (row of the peptide table or None, all rows whose gene or UniProt ID contains the query).
    """
    query_clean = query.strip()
    exact_hits = df[
        (df["uniprot_id"].str.upper() == query_clean.upper())
        | (df["gene"] == query_clean.upper())
    ]
    partial_hits = df[
        df["uniprot_id"].str.contains(query_clean, case=False, na=False, regex=False)
        | df["gene"].str.contains(query_clean, case=False, na=False, regex=False)
    ]
    hits = exact_hits if not exact_hits.empty else partial_hits
    return (None if hits.empty else hits.iloc[0]), partial_hits

def show_protein_header(query, protein, partial_hits):
    """Title with the protein name and its UniProt link, and notes on other proteins that match the query."""
    uniprot = protein["uniprot_id"]
    gene = protein["gene"]
    desc = protein["desc"] if "desc" in protein else ""

    if desc:
        st.markdown(f"### Protein: **{gene}** ({desc}) ([{uniprot}](https://www.uniprot.org/uniprot/{uniprot}))")
    else:
        st.markdown(f"### Protein: **{gene}** ([{uniprot}](https://www.uniprot.org/uniprot/{uniprot}))")

    # Other proteins that contain the query
    query_clean = query.strip()
    other_genes = [g for g in partial_hits["gene"].drop_duplicates().tolist() if g != gene]
    if other_genes:
        shown = ", ".join(other_genes[:12])
        more = f" and {len(other_genes) - 12} more" if len(other_genes) > 12 else ""
        st.caption(f"Other proteins matching '{query_clean}': {shown}{more}. Type the full name to see one of them.")
    other_entries = [u for u in df.loc[df["gene"] == gene, "uniprot_id"].drop_duplicates().tolist() if u != uniprot]
    if other_entries:
        st.caption(f"{gene} has other UniProt entries in the data: {', '.join(other_entries[:8])}. Search by UniProt ID to see them.")

def open_on_search(condition):
    """Button of the Compare page: show one comparison of the same protein on the Search page."""
    if condition in conditions:
        st.session_state["condition_select"] = condition
        remember_choice("condition_select", condition)
    st.session_state["nav_page"] = "Search"

def open_compare(gene):
    """Button of the tutorial: show a protein on the Compare page, with every comparison."""
    st.session_state["search_term"] = gene
    st.session_state["compare_conditions"] = list(conditions)
    st.session_state["nav_page"] = "Compare"

def open_complex(group, model, condition):
    """Button of the tutorial: show one structural model on the PN Machinery page in one comparison."""
    st.session_state["cx_group"] = group
    st.session_state["cx_model"] = model
    remember_choice("cx_group", group)
    remember_choice("cx_model_" + group, model)
    if condition in conditions:
        st.session_state["condition_select"] = condition
        remember_choice("condition_select", condition)
    st.session_state["nav_page"] = "PN Machinery"

def toggle_compare_conflicts():
    """Button under the map of the Compare page: add or hide the peptides with conflicting directions."""
    st.session_state["cmp_show_conflicts"] = not st.session_state.get("cmp_show_conflicts", False)

def toggle_compare_ns():
    """Button under the map of the Compare page: add or hide the peptides that do not pass the cutoffs."""
    st.session_state["cmp_show_ns"] = not st.session_state.get("cmp_show_ns", False)

COMPARE_GROUP_LABELS = {"aging": "WT aging", "q35aging": "Q35 aging", "polyq": "polyQ",
                        "myosin15": "myosin-ts", "myosin25": "myosin-ts"}

# ============================================================
# NAVIGATION CONTROLLER
# ============================================================
page = st.radio(
    "Main Navigation", 
    ["Search", "Compare", "PN Machinery", "About", "Guides", "Tutorial"], 
    horizontal=True,
    label_visibility="collapsed",
    key="nav_page"
)

# ============================================================
# DYNAMIC SIDEBAR VISIBILITY LOGIC
# ============================================================
# If the user is on 'About', 'Guides' or 'Tutorial', we inject CSS to completely hide the sidebar.
if page in ["About", "Guides", "Tutorial"]:
    st.markdown("""
        <style>
        [data-testid="stSidebar"] {
            display: none !important;
        }
        [data-testid="stSidebarCollapsedControl"] {
            display: none !important;
        }
        </style>
    """, unsafe_allow_html=True)

# SPACER for fixed navbar
st.markdown('<div style="height: 30px;"></div>', unsafe_allow_html=True)

# ============================================================
# PAGE CONTENT
# ============================================================

if page == "About":
    st.markdown("<h1>About Protein Whisper</h1>", unsafe_allow_html=True)
    st.markdown("""
    **Protein Whisper** is an interactive visualization tool designed to explore TMT-based Limited Proteolysis-Mass Spectrometry (TMT-LiP-MS) data. It allows researchers to map peptide-level structural alterations directly onto AlphaFold2-predicted 3D protein structures.
    """)
    
    # --- Workflow Image (Half Size using columns) ---
    if os.path.exists("workflow.png"):
        c_img, c_spacer = st.columns([1, 1])
        with c_img:
            st.image("workflow.png", caption="Protein Whisper Workflow")

    st.markdown("---")

    # --- Table Information (Detailed) ---
    st.markdown("### Dataset Overview")
    st.markdown("""
    The data integrate three proteomics measurements in *C. elegans* across aging, polyQ expression and a temperature-sensitive myosin mutant (myosin-ts): protein conformation at peptide resolution, protein solubility and total protein abundance.
    Each row of the conformation data corresponds to an identified peptide mapped to its parent protein, with experimental log₂-fold changes derived from TMT-based quantitative proteomics.
    """)

    c1, c2 = st.columns(2)

    with c1:
        st.markdown("**Experimental Conditions:**")
        st.markdown("""
        1. **WT Aging:** Day 6 and day 9 vs day 1 of adulthood
        2. **PolyQ:** Q24/35/40 in body wall muscle vs WT (day 1 adults)
        3. **Q35 Aging:** Q35 at day 1, day 6 and day 9 vs WT day 1, and the genotype × age interaction at day 9 (*Q35/wt aging*)
        4. **Myosin-ts:** *unc-54(e1301)* vs WT at 15 °C (permissive) and 25 °C (restrictive)
        """)

        st.markdown("**Fractions:**")
        st.markdown("""
        - **Conformation (PK):** Proteinase K accessibility of each peptide in the native soluble lysate (structural measurement).
        - **Solubility:** Protein abundance in the soluble and insoluble pellet fractions (no pellet data for myosin-ts).
        - **Total Abundance:** Total protein abundance in the whole lysate.
        """)

    with c2:
        st.markdown("**Column Descriptions:**")
        st.markdown("""
        - **Log₂(…)**: Replicate-level changes in abundance or PK accessibility relative to the indicated control.
        - **AvgLog₂(…)**: Average log₂-fold change across biological replicates.
        - **Pval(…) and AdjPval(…)**: Statistical significance and FDR-adjusted values, respectively.
        """)

        st.markdown("**Direction of Change:**")
        st.markdown("""
        - **Conformation:** A positive value means decreased and a negative value increased PK accessibility. Fully tryptic peptides are shown as measured; the ratios of semi-tryptic peptides, which increase when PK accessibility increases, are multiplied by −1.
        - **Solubility:** More protein in the pellet, or less in the soluble fraction, means the protein has become more insoluble. Both fractions are corrected for the change in total abundance.
        """)

    # NOTE: The Color Code Legend has been removed as requested.

    st.markdown("---")

    # --- Results summary (computed from the table) ---
    st.markdown("### Results at a Glance")
    st.markdown("""
    The table lists, for every comparison, how many peptides change in PK accessibility (at least a 2-fold change and FDR ≤ 0.05) and how many proteins they belong to.
    All counts are computed from the data shown on this site.
    """)

    summary = condition_summary(1.0, 0.05, DATA_SIGNATURE)
    table_lines = [
        "| Comparison | Peptides quantified | Peptides changed | Less PK-accessible | More PK-accessible | Proteins changed | Share of quantified proteins |",
        "|:--|--:|--:|--:|--:|--:|--:|",
    ]
    for cond, s in summary.iterrows():
        table_lines.append(
            f"| {cond} | {s['peptides_quantified']:,} | {s['peptides_changed']:,} | {s['less']:,} | {s['more']:,} | "
            f"{s['proteins_changed']:,} | {pct_text(s['proteins_changed'], s['proteins_quantified'])} |"
        )
    st.markdown("\n".join(table_lines))
    st.caption("For *Q35/wt aging*, less or more PK-accessible means that accessibility decreases or increases more with age in Q35 animals than in WT animals.")

    def _n(cond, key):
        return int(summary.loc[cond, key]) if cond in summary.index else 0

    def _share(cond):
        return pct_text(_n(cond, "proteins_changed"), _n(cond, "proteins_quantified"))

    def _less_share(cond):
        return pct_text(_n(cond, "less"), _n(cond, "peptides_changed"))

    st.markdown("**What the numbers mean:**")
    st.markdown(f"""
    - **Aging.** Conformational change is the dominant feature of the aging proteome. By day 6, {_n('wt day6/wt day1', 'proteins_changed'):,} proteins ({_share('wt day6/wt day1')} of those quantified) carry at least one peptide with changed PK accessibility, rising to {_n('wt day9/wt day1', 'proteins_changed'):,} ({_share('wt day9/wt day1')}) by day 9, whereas fewer than 20% of proteins change in solubility or in total abundance. Most changed peptides become less accessible ({_less_share('wt day6/wt day1')} at day 6 and {_less_share('wt day9/wt day1')} at day 9). The changes concentrate in the proteostasis network (chaperones such as HSP90 and TRiC, the proteasome and the ribosome) and map onto functional surfaces of these machines.
    - **PolyQ.** The number of proteins with changed conformation scales with polyQ length: {_n('Q24/wt', 'proteins_changed'):,}, {_n('Q35/wt', 'proteins_changed'):,} and {_n('Q40/wt', 'proteins_changed'):,} proteins in Q24, Q35 and Q40 animals. Changes are already present with soluble Q24 and precede changes in solubility and abundance. More than half of the proteins altered in each polyQ line are also altered in WT animals at day 9, and they extend beyond the muscle cells that express polyQ.
    - **Q35 aging.** For {_n('Q35/wt aging', 'peptides_changed'):,} peptides from {_n('Q35/wt aging', 'proteins_changed'):,} proteins, the change with age differs between Q35 and WT animals (genotype × age interaction at day 9). These changes concentrate in the same folding, degradation and translation machines that are remodeled in aged WT animals and in young polyQ animals.
    - **Myosin-ts.** At the permissive temperature, where the animals move normally, {_n('myosin-ts 15°C/wt 15°C', 'proteins_changed'):,} proteins already differ in conformation from WT, and the chaperone response is selective for the HSP-16 family of small heat shock proteins. At the restrictive temperature, where myosin-ts misfolds and the animals are paralyzed, the changes spread to {_n('myosin-ts 25°C/wt 25°C', 'proteins_changed'):,} proteins, including sarcomeric proteins, chaperones, the ribosome and the proteasome.
    """)

    st.markdown("---")

    st.markdown("### How to Read a Change in PK Accessibility")
    st.markdown(DIRECTION_HELP)


elif page == "Guides":
    st.title("User Guide")
    st.markdown("New to the site? The **Tutorial** tab walks through one protein step by step.")

    st.markdown("### 1. Navigation")
    st.info("Click the **Search** tab in the top navigation bar to begin your analysis.")

    st.markdown("---")

    st.markdown("### 2. Configuring Your Search")
    st.markdown("""
    Once on the Search page, use the **Sidebar** (left panel) to control the analysis:
    
    1.  **Search Query:** Enter a *C. elegans* gene symbol (e.g., `UNC-54`) or a UniProt ID. An exact match is shown first; other proteins that contain the query are listed below the title.
    2.  **Stress Condition:** Select the specific experimental comparison (e.g., *wt day9/wt day1* for aging or *Q40/wt* for polyQ). Each comparison is described under **About this comparison** on the Search page.
    3.  **Filter Settings:**
        * **Fold-change cutoff:** Set the threshold for magnitude of change (default: 1.0, a 2-fold change).
        * **AdjPval cutoff:** Set the threshold for statistical significance (default: 0.05).
    4.  **Visualization:** Choose how significant peptides are colored: by the direction of the change (purple = less PK-accessible, blue = more PK-accessible, as in the figures of the study), as a fold-change heatmap (the same two colors, stronger for a larger change), or by peptide type.
    """)

    st.markdown("---")

    st.markdown("### 3. Result Summary")
    st.markdown("""
    The summary above the structure explains the result for the selected protein and comparison:

    * **Changed peptides:** How many peptides of the protein were quantified, how many change in PK accessibility at your filter settings, and how many become less or more accessible.
    * **What this means:** A plain-language reading of the direction of change, and the largest changes with their residue positions.
    * **In the whole proteome:** How many peptides and proteins change in the same comparison, for context.
    * **Changed peptides table:** Position, sequence, peptide type, fold change and FDR of every changed peptide.

    A **positive** value means a peptide is **less** PK-accessible (protected) and a **negative** value means it is **more** PK-accessible (exposed). See *How to Read a Change in PK Accessibility* on the **About** page.
    """)

    st.markdown("---")

    st.markdown("### 4. Interactive Dashboard")
    st.markdown("""
    The main view connects structural locations with mass spectrometry data:

    * **The Structure (Left):** An AlphaFold2 predicted model of the protein.
    * **The Volcano Plot (Right):**
        * **Dots:** Represent individual peptides.
        * **Grey dots:** Non-significant peptides (below your filter settings).
        * **Colored dots:** Significant peptides. Purple marks less PK-accessible and blue marks more PK-accessible peptides, as in the figures of the study. The same colors are used on the structure and in the linear peptide map.
        * **X axis:** Less PK-accessible peptides are on the right and more PK-accessible peptides are on the left.

    **How to Interact:**
    * **Hover over the Plot:** Hovering over a dot highlights that specific peptide sequence in **Yellow** on the 3D structure.
    * **Hover over the Structure:** Hovering over the protein residues highlights the corresponding data point on the volcano plot (the dot becomes larger).
    """)

    st.markdown("---")

    st.markdown("### 5. Linear Peptide Map")
    st.markdown("""
    Below the dashboard, the same peptides are drawn along the protein sequence:

    * **Peptide bars:** Each bar is one peptide at its residue positions. Bars pointing up are less PK-accessible and bars pointing down are more PK-accessible; the height is the log₂ change. By default only the peptides that pass your filter settings (dashed lines) are drawn, in color.
    * **Non-significant peptides:** The button **Add non-significant peptides** at the lower right of the map adds the peptides that do not pass your filter settings, as grey bars.
    * **Domain bar:** The protein domains are drawn below the peptides on the residue axis, so you can see which domains carry the changes. Domains come from InterPro (entries of type *domain*; structural superfamilies for proteins without one). HSP90 (DAF-21), RPN-1, RPN-13 and RAD-23 use the domain boundaries of the study's figures.
    * **Conflicting peptides:** When two changed peptides cover the same residues but point in opposite directions (one less and one more PK-accessible, sharing at least half of the shorter peptide), the direction there is ambiguous and both are left out of the map by default. The button **Add conflicting peptides** at the lower right of the map adds them as pale, outlined bars. They are always in the volcano plot and are marked in the table of changed peptides.
    * **Domains table:** Lists every domain with its residues and the number of quantified and changed peptides that overlap it.
    """)

    st.markdown("---")

    st.markdown("### 6. Abundance Data")
    st.markdown("""
    At the bottom of the Search page, one chart shows the soluble fraction, the pellet fraction and the total abundance of the protein on a shared log₂ scale:
    * **Soluble and Pellet:** More protein in the pellet, or less in the soluble fraction, means the protein has become more insoluble.
    * **Total:** The change in the overall protein level.
    * **Bars and points:** Each bar is the mean log₂ change and each point is one biological replicate. A bar is colored when the change passes your filter settings (red for an increase, blue for a decrease) and grey when it does not. The fold change and the FDR (adjusted P-value) are written beside each bar. A fraction that was not measured in a comparison is left out.
    * The text beside the chart states whether solubility and total abundance change at your filter settings.
    """)

    st.markdown("---")

    st.markdown("### 7. Compare Page")
    st.markdown("""
    The **Compare** tab shows one protein in all comparisons at once. It uses the protein and the filter settings of the sidebar, so you can move between **Search** and **Compare** without typing the protein again.

    * **Comparisons to show:** Remove or add comparisons in the box at the top of the page.
    * **Summary table:** One row per comparison with the number of quantified and changed peptides, split into less and more PK-accessible, and the change of the protein in the soluble fraction, the pellet fraction and total abundance. A bold value with a colored arrow passes your filter settings.
    * **Peptide map across comparisons:** One row per comparison on a shared residue axis above the domain bar, with the same log₂ scale in every row. Bars at the same position in several rows mark a region that changes in several comparisons. The two buttons at the lower right add the conflicting and the non-significant peptides, as on the Search page.
    * **Peptides across comparisons:** States how many peptides change in more than one comparison and whether any of them change in opposite directions. The table lists the log₂ change of each of these peptides in every comparison.
    * **Structures side by side:** Two comparisons of your choice on the AlphaFold model. Rotating or zooming one structure moves the other.
    * **Open on the Search page:** Choose a comparison under the summary table to see it in detail on the Search page.
    """)

    st.markdown("---")

    st.markdown("### 8. PN Machinery Page")
    st.markdown("""
    The **PN Machinery** tab shows the proteostasis network (PN) machinery of the study on the structures used in the manuscript, colored with the data of the comparison chosen in the sidebar.

    * **Machine and model:** Choose HSP90, TRiC, the 26S proteasome or the ribosome, and then one of its structures, for example the HSP90 client-maturation and client-loading complexes, open and closed TRiC, the substrate-free and substrate-engaged proteasome, or the collided disome. The line under the two boxes names the PDB entry, its reference and where the model is used in the study.
    * **Structure:** The structures are human. Every *C. elegans* subunit is placed on its human orthologue by sequence alignment, and the residues of its changed peptides are colored: purple for less and blue for more PK-accessible, as everywhere on the site. Drag to rotate and scroll to zoom; **Reset view** returns to the opening orientation, which is the one of the figures of the study.
    * **View:** *As in Figure 2* draws the structure as in the figures of the study: a transparent surface tinted by chain with the ribbon inside, and opaque patches for the changed peptides (the ribosome as atoms). It loads the PDB entry from the RCSB PDB, which takes a few seconds for the large machines. Hover to see the subunit and, on a patch, the changed peptide. *Ribbons (fast)* is a light backbone view that opens at once; hovering there also gives the residue number in the structure and in the *C. elegans* protein, and its buttons switch between cartoon and beads and hide the RNA of the ribosome.
    * **Subunits in this model:** Each *C. elegans* protein of the model with its human orthologue, its part of the machine, its chains, and the number of quantified and changed peptides in the comparison. A selector opens one subunit on the Search page.
    * **Orthologue mapping:** The table of *C. elegans*–human pairs for the machine, with UniProt accessions, sequence identity and the models that contain each subunit. Below the table, choose a pair to convert a *C. elegans* residue number into the human one and to see the alignment.
    * A changed peptide is shown only when its residues are present in the model. The count above the structure says how many are.
    """)

elif page == "Tutorial":
    # The numbers in this text and the screenshots in tutorial/ come from the same data (Table S1, 12-13-26 build)
    # at the default filter settings. Refresh both together when the data or the page layout changes.
    st.title("Tutorial")
    st.markdown("""
    This walk-through follows one protein, **HSP90 (DAF-21)**, through the Search page and then the Compare and PN Machinery pages.
    It uses the aging comparison *wt day9/wt day1* (wild-type animals at day 9 vs day 1 of adulthood) with the default
    filter settings and takes about five minutes. Each step says what to do and what to read from the page.
    """)
    st.button("Open this example on the Search page", key="tutorial_open_1",
              on_click=open_example, args=(TUTORIAL_GENE, TUTORIAL_CONDITION))

    st.markdown("---")
    st.markdown("### 1. Find the protein")
    st.markdown("""
    On the **Search** page, type a gene symbol (`DAF-21`) or a UniProt ID (`Q18688`) in the sidebar and press Enter.
    Then choose the comparison under **Stress condition**, here *wt day9/wt day1*. The title shows the protein name
    with a link to its UniProt entry.
    """)
    tutorial_image("1_search.png")

    st.markdown("---")
    st.markdown("### 2. Read the summary")
    st.markdown("""
    The green box gives the result in one line: **5 of 118** quantified peptides of HSP90 change in PK accessibility
    at day 9, and all 5 are **less** PK-accessible. Below the box:

    * **What this means** puts the direction into words. A less PK-accessible (protected) region has become more compact or more stably folded, or it is covered by a binding partner.
    * **Largest changes** names the residues with the strongest changes, here 664–687, 591–601 and 76–88.
    * **In the whole proteome** gives the context. In this comparison 4,891 peptides in 1,754 proteins change, so HSP90 is one of about a third of the quantified proteins that change with age.
    * **Changed peptides of DAF-21 (5)** opens a table with the position, sequence, fold change and FDR of each changed peptide.
    """)
    tutorial_image("2_summary.png")

    st.markdown("---")
    st.markdown("### 3. Find the changes on the structure")
    st.markdown("""
    The structure on the left is the AlphaFold model of the protein. Changed peptides are colored on it:
    **purple** is less PK-accessible and **blue** is more PK-accessible. The volcano plot on the right shows every
    quantified peptide. Changed peptides are colored and lie outside the dashed lines; grey dots do not pass the filter.

    * Drag the structure to rotate it and scroll to zoom.
    * Hover over a dot in the volcano plot to highlight that peptide in yellow on the structure.

    For HSP90, all five changed peptides are purple and lie on the right side of the volcano plot.
    """)
    tutorial_image("3_structure.png")

    st.markdown("---")
    st.markdown("### 4. Read the linear peptide map")
    st.markdown("""
    The map draws the changed peptides along the sequence, above the domains of the protein. A bar pointing up is less
    PK-accessible, a bar pointing down is more PK-accessible, and its height is the log₂ change. Only peptides that
    pass the filter (dashed lines) are drawn. Click **Add non-significant peptides** at the lower right of the map to
    add the others as grey bars.

    For HSP90, two changed peptides (76–88 and 163–170) lie in the N-terminal ATP-binding domain (NTD) and three
    (591–601, 664–687 and 688–699) in the C-terminal domain (CTD). None lies in the middle domain (MD).
    **Domains of DAF-21** opens a table with these counts.
    """)
    tutorial_image("4_linear_map.png")

    st.markdown("---")
    st.markdown("### 5. Check solubility and abundance")
    st.markdown("""
    The chart at the bottom shows how the protein itself changes: its soluble fraction, its pellet fraction and its
    total abundance, each with one point per replicate. A bar is colored only when the change passes the filter.

    For HSP90 at day 9 all three bars are grey. The pellet fraction rises 1.5-fold, which is below the 2-fold cutoff,
    so the text beside the chart reads "no change at these cutoffs" for both solubility and total abundance. HSP90
    therefore changes in conformation without a change in solubility or abundance at these settings.
    """)
    tutorial_image("5_abundance.png")

    st.markdown("---")
    st.markdown("### 6. Adjust the filter and the colors")
    st.markdown("""
    **Filter Settings** in the sidebar decide which peptides count as changed everywhere on the page: in the summary,
    on the structure, in the volcano plot and in the linear peptide map. Lower the fold-change cutoff to see weaker
    changes, or lower the AdjPval cutoff to keep only the most significant ones.

    **Visualization Settings** choose how changed peptides are colored: by the direction of the change (purple and
    blue, the default), as a fold-change heatmap, or by peptide type.
    """)
    tutorial_image("6_settings.png")

    st.markdown("---")
    st.markdown("### 7. Compare another condition")
    st.markdown("""
    Change **Stress condition** to *Q35 day9/wt day1* to see HSP90 in aged polyQ animals. Now **10** peptides change:
    8 are less and 2 are more PK-accessible.

    Three of these peptides cover the same residues (664–687) but point in opposite directions, so the direction at
    those residues is ambiguous. The map leaves such peptides out and says so in its caption. Click
    **Add conflicting peptides (3)** at the lower right of the map to draw them as pale, outlined bars. They are also
    marked in the table of changed peptides.
    """)
    st.button("Open this comparison on the Search page", key="tutorial_open_2",
              on_click=open_example, args=(TUTORIAL_GENE, TUTORIAL_CONDITION_2))
    tutorial_image("7_conflicts.png")

    st.markdown("---")
    st.markdown("### 8. See all comparisons at once")
    st.markdown("""
    The **Compare** tab shows the same protein in every comparison on one page, so you do not have to switch the
    stress condition one by one. The green box and the table give the counts.
    HSP90 changes in **9 of 11** comparisons, and the most peptides change in *Q35 day9/wt day1* (10 of 118).
    The table also lists the change of HSP90 in the soluble fraction, the pellet fraction and total abundance for
    each comparison.
    """)
    st.button("Open HSP90 on the Compare page", key="tutorial_open_3", on_click=open_compare, args=(TUTORIAL_GENE,))
    tutorial_image("8a_compare_summary.png")
    st.markdown("""
    The peptide map below the table has one row per comparison on the same residue axis. Bars at the same position
    in several rows mark a region that changes in several comparisons. For HSP90, residues 76–88 in the N-terminal
    domain are less PK-accessible in both aging comparisons and in Q35 animals at day 6 and day 9. The three polyQ
    comparisons at day 1 share a different change, at residues 573–582 in the C-terminal domain.
    """)
    tutorial_image("8b_compare_map.png")
    st.markdown("""
    Further down the page:

    * **Peptides changed in at least one comparison** opens a table with the log₂ change of each peptide in every comparison.
    * **Structures Side by Side** shows two comparisons on the structure. Rotating one structure rotates the other.
    """)

    st.markdown("---")
    st.markdown("### 9. See HSP90 in its complexes")
    st.markdown("""
    The **PN Machinery** tab places the changed peptides on the human structures used in the study. No *C. elegans*
    structure of these complexes exists, so HSP90 (DAF-21) is placed on human HSP90α by sequence alignment (78% identical
    residues). In *wt day9/wt day1*, four of the five changed peptides lie on residues that are present in the
    client-maturation complex of HSP90 with p23 and the glucocorticoid receptor. The fifth is the C-terminal tail
    (residues 688–699), which is not resolved in this model. Both protomers are colored, because the data are averages
    over all HSP90 molecules in the animal.
    """)
    st.button("Open HSP90 on the PN Machinery page", key="tutorial_open_4", on_click=open_complex, args=("HSP90", "7KRJ", TUTORIAL_CONDITION))
    tutorial_image("9_complexes.png")
    st.markdown("""
    * The structure is drawn as in Figure 2 of the study and can be rotated. Hover over a purple patch to see the changed peptide there.
    * Under **View**, choose *Ribbons (fast)* for a light backbone view that also gives residue numbers in DAF-21.
    * Under **Model**, choose the client-loading complex to see the same peptides on HSP90 bound to HSP70 and HOP.
    * Under **Machine**, choose TRiC, the 26S proteasome or the ribosome.
    * **Orthologue mapping** below the structure lists the *C. elegans*–human pairs and converts residue numbers.
    """)

    st.markdown("---")
    st.markdown("### What this told us about HSP90")
    st.markdown("""
    * At day 9, five peptides of HSP90 are less PK-accessible. They lie in the N-terminal ATP-binding domain and in the C-terminal domain.
    * Its solubility and total abundance do not change at the default cutoffs.
    * In aged Q35 animals more peptides change, and one region gives conflicting readings.
    * Across all comparisons, HSP90 changes in 9 of 11. The aging comparisons share a change in the N-terminal domain, and the polyQ comparisons share one in the C-terminal domain.
    * On the human HSP90 complexes, the day-9 peptides lie in the N-terminal and C-terminal domains of both protomers.

    The same steps work for any protein. The **Guides** tab describes each part of the page in detail, and the
    **About** tab describes the datasets and how to read a change in PK accessibility.
    """)

elif page == "Search":
    # --- Sidebar for inputs (shared with the Compare page) ---
    query, selected_condition, fc_cutoff, p_cutoff, color_mode = sidebar_inputs(page)

    # --- Main Content ---
    if not query:
        st.markdown("<h2 style='text-align: center; color: #19CFE2;'>Structure Viewer</h2>", unsafe_allow_html=True)
        st.info("Type a C. elegans gene name or UniProt ID in the **sidebar** to explore a protein.")
    else:
        # Search Logic (an exact gene or UniProt match is shown first)
        protein, partial_hits = find_protein(query)

        if protein is None:
            st.error(f"No protein found for '{query}'.")
        else:
            uniprot = protein["uniprot_id"]
            gene = protein["gene"]

            # --- Header Display ---
            show_protein_header(query, protein, partial_hits)

            st.markdown("#### Protein Conformational Changes")

            # --- Filtering ---
            avg_col = f"AvgLog₂({selected_condition}).conformation"
            pval_col = f"AdjPval({selected_condition}).conformation"
            prot_all = df[df["uniprot_id"] == uniprot]

            # Identify Significant vs Non-Significant (peptides quantified in this comparison)
            peps = prot_all[prot_all[avg_col].notna() & prot_all[pval_col].notna()].copy()
            peps["is_sig"] = (peps[avg_col].abs() >= fc_cutoff) & (peps[pval_col] <= p_cutoff)

            sig_count = int(peps["is_sig"].sum())
            n_quant = len(peps)
            n_less = int((peps["is_sig"] & (peps[avg_col] > 0)).sum())
            n_more = int((peps["is_sig"] & (peps[avg_col] < 0)).sum())
            pos_label, neg_label = direction_labels(selected_condition)
            change_suffix = " with age in Q35 than in WT" if selected_condition == INTERACTION_CONDITION else ""
            fold_cutoff_text = f"{2 ** fc_cutoff:.3g}-fold"

            if prot_all.empty:
                  st.warning("No peptides found for this protein.")
            elif peps.empty:
                  st.info(f"No peptide of {gene} was quantified in this comparison ({len(prot_all)} {'peptide' if len(prot_all) == 1 else 'peptides'} in the other comparisons).")
            else:
                  if sig_count > 0:
                      st.success(
                          f"**{sig_count} of {n_quant}** quantified peptides change in PK accessibility "
                          f"(at least {fold_cutoff_text}, FDR ≤ {p_cutoff:g}): "
                          f"**{n_less}** {pos_label} and **{n_more}** {neg_label}."
                      )
                  else:
                      st.info(f"No significant peptides found ({n_quant} peptides quantified). Adjust filters to see changes.")

            # --- Explanation of the result ---
            sig_peps = peps[peps["is_sig"]].sort_values(["Start position", "End position"])
            at_mutation_site = mutation_site_mask(gene, selected_condition, sig_peps)
            read_peps = sig_peps[~at_mutation_site]
            if not peps.empty:
                reading = interpret_protein(
                    gene, n_quant,
                    int((read_peps[avg_col] > 0).sum()), int((read_peps[avg_col] < 0).sum()),
                    selected_condition
                )
                if sig_count > 0 and read_peps.empty:
                    reading = "The changed peptides all lie at the mutation site (see the note below)."
                st.markdown(f"**What this means:** {reading}")

                if not read_peps.empty:
                    top = read_peps.reindex(read_peps[avg_col].abs().sort_values(ascending=False).index).head(3)
                    top_text = "; ".join(
                        f"residues {int(r['Start position'])}–{int(r['End position'])} "
                        f"({fold_text(r[avg_col])} {'less' if r[avg_col] > 0 else 'more'} accessible{change_suffix})"
                        for _, r in top.iterrows()
                    )
                    largest = "Largest change" if len(top) == 1 else "Largest changes"
                    st.markdown(f"**{largest}:** {top_text}.")

                if at_mutation_site.any():
                    site_text = " and ".join(
                        f"{int(r['Start position'])}–{int(r['End position'])}"
                        for _, r in sig_peps[at_mutation_site].iterrows()
                    )
                    st.markdown(f"**Note:** {MUTATION_SITE_NOTE} Here this applies to residues {site_text}.")

            cond_stats = condition_summary(fc_cutoff, p_cutoff, DATA_SIGNATURE)
            if selected_condition in cond_stats.index:
                cs = cond_stats.loc[selected_condition]
                if cs["peptides_changed"] > 0:
                    st.markdown(
                        f"**In the whole proteome:** this comparison changes {cs['peptides_changed']:,} of "
                        f"{cs['peptides_quantified']:,} quantified peptides "
                        f"({pct_text(cs['peptides_changed'], cs['peptides_quantified'])}), in {cs['proteins_changed']:,} of "
                        f"{cs['proteins_quantified']:,} proteins ({pct_text(cs['proteins_changed'], cs['proteins_quantified'])}). "
                        f"{pct_text(cs['less'], cs['peptides_changed'])} of the changed peptides are {pos_label}."
                    )
                else:
                    st.markdown(
                        f"**In the whole proteome:** no peptide passes these cutoffs in this comparison "
                        f"({cs['peptides_quantified']:,} peptides quantified)."
                    )

            with st.expander("About this comparison"):
                st.markdown(f"**{selected_condition}.** {describe_condition(selected_condition)}")
                finding = CONDITION_FINDINGS.get(condition_group(selected_condition))
                if finding:
                    st.markdown(finding)

            if sig_count > 0:
                with st.expander(f"Changed peptides of {gene} ({sig_count})"):
                    peptide_table = pd.DataFrame({
                        "Residues": [f"{int(s)}–{int(e)}" for s, e in zip(sig_peps["Start position"], sig_peps["End position"])],
                        "Peptide": sig_peps["Peptide sequence"].astype(str).tolist(),
                        "Type": ["fully tryptic" if str(t).lower().startswith("full") else "semi-tryptic" for t in sig_peps["Peptide type"]],
                        "Log₂": [f"{float(v):+.2f}" for v in sig_peps[avg_col]],
                        "Change": [f"{fold_text(v)} {'less' if v > 0 else 'more'} accessible" for v in sig_peps[avg_col]],
                        "FDR": [f"{float(v):.1e}" for v in sig_peps[pval_col]],
                    })
                    sig_conflict = conflicting_direction_mask(
                        sig_peps["Start position"], sig_peps["End position"], sig_peps[avg_col], np.ones(len(sig_peps), dtype=bool))
                    if at_mutation_site.any() or sig_conflict.any():
                        peptide_table["Note"] = [
                            "; ".join(note for note, flag in (("G387R site (trypsin cleavage)", site),
                                                              ("opposite change in an overlapping peptide", clash)) if flag)
                            for site, clash in zip(at_mutation_site, sig_conflict)
                        ]
                    st.dataframe(peptide_table, hide_index=True)
                    st.caption(f"Positive Log₂ values mean {pos_label} and negative values mean {neg_label}. "
                               "The dots flank the peptide: the residue before the first dot and after the last dot are its neighbors in the protein.")

            with st.expander("How to read a change in PK accessibility"):
                st.markdown(DIRECTION_HELP)

            # --- Prepare Data for Visualization ---
            viz_df, cmap, norm = build_viz_df(peps, avg_col, pval_col, color_mode)

            # --- Download Structure ---
            st.markdown("---")
            structure_text, model_url, file_format, error_msg = download_structure(uniprot)

            if structure_text is None:
                st.error("No AlphaFold model available.")
            elif viz_df.empty:
                st.warning("Structure available, but no peptides to map.")
            else:
                # --- RENDER INTERACTIVE DASHBOARD ---
                # Pass thresholds and condition name to function
                html_view = render_interactive_dashboard(
                    structure_text, file_format, viz_df, fc_cutoff, p_cutoff, selected_condition
                )
                show_html(html_view, 650)
                
                # Legend for the peptide colors (only when there are significant peptides)
                if color_mode == COLOR_MODE_DIRECTION and sig_count > 0:
                    show_color_key([(PK_LESS_COLOR, pos_label), (PK_MORE_COLOR, neg_label), (PK_NS_COLOR, "not significant")])
                elif color_mode == COLOR_MODE_HEATMAP and sig_count > 0:
                    c_left, c_rest = st.columns([1, 2])

                    with c_left:
                          fig_cb, ax_cb = plt.subplots(figsize=(1, 0.1))
                          cb1 = plt.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=ax_cb, orientation="horizontal")
                          cb1.set_label(r"Log$_2$FC", fontsize=6, fontname='Arial')
                          cb1.ax.tick_params(labelsize=6)
                          for label in cb1.ax.get_xticklabels():
                              label.set_fontname('Arial')
                          show_fig(fig_cb)
                          plt.close(fig_cb)
                    st.caption(f"Peptide colors: purple (positive) = {pos_label}; blue (negative) = {neg_label}; "
                               "a stronger color is a larger change; grey = not significant.")
                elif color_mode == COLOR_MODE_TYPE and sig_count > 0:
                    st.caption("Peptide colors: red = fully tryptic; cyan = semi-tryptic; grey = not significant. The direction of change is shown on the volcano plot.")

                st.info("💡 **Interactive:** Hover over a dot on the volcano plot to see it on the structure. Grey dots are non-significant.")

            # --- Linear Peptide Map (peptides and domains along the sequence) ---
            if not viz_df.empty:
                st.markdown("---")
                st.markdown("#### Linear Peptide Map")

                domains, protein_length, domain_source, domains_available = get_protein_domains(uniprot)
                map_length = int(max(
                    protein_length or 0,
                    viz_df["end"].max(),
                    max((d["end"] for d in domains), default=0),
                ))
                n_domain_rows = assign_domain_rows(domains)

                # Changed peptides that point in opposite directions at the same residues are left out
                # unless the button under the map has added them
                map_conflict = conflicting_direction_mask(viz_df["start"], viz_df["end"], viz_df["log2fc"], viz_df["is_significant"])
                n_map_conflict = int(map_conflict.sum())
                show_conflicts = n_map_conflict > 0 and bool(st.session_state.get("map_show_conflicts", False))
                # Peptides that do not pass the cutoffs are left out as well, unless their button has added them
                n_map_ns = int((~viz_df["is_significant"]).sum())
                show_ns = n_map_ns > 0 and bool(st.session_state.get("map_show_ns", False))
                map_df = viz_df.assign(conflict=map_conflict)
                if not show_conflicts:
                    map_df = map_df[~map_df["conflict"]]
                if not show_ns:
                    map_df = map_df[map_df["is_significant"]]

                with plt.rc_context(MAP_FONT):
                    fig_map = draw_linear_map(gene, selected_condition, map_df, domains, n_domain_rows, map_length,
                                              fc_cutoff, pos_label, neg_label)
                    show_fig_wide(fig_map)
                plt.close(fig_map)

                map_caption = (
                    "Each bar is one peptide, drawn at its residues; the height is the log₂ change. Colored bars pass "
                    "the cutoffs (dashed lines) and have the same colors as on the structure."
                )
                if show_ns:
                    map_caption += (f" The {n_map_ns} grey {'bar is a peptide that does' if n_map_ns == 1 else 'bars are peptides that do'} "
                                    "not pass the cutoffs.")
                elif n_map_ns:
                    map_caption += (f" The {n_map_ns} {'peptide that does' if n_map_ns == 1 else 'peptides that do'} not pass the cutoffs "
                                    f"{'is' if n_map_ns == 1 else 'are'} not drawn; a button adds them in grey.")
                if int(map_df["is_significant"].sum()) == 0:
                    map_caption += " No changed peptide is drawn for this protein at these settings."
                if show_conflicts:
                    map_caption += (
                        f" The {n_map_conflict} pale, outlined {'bar is a changed peptide' if n_map_conflict == 1 else 'bars are changed peptides'} "
                        "whose direction conflicts with an overlapping changed peptide, so the direction at those residues is ambiguous "
                        "(marked in the table of changed peptides)."
                    )
                elif n_map_conflict:
                    map_caption += (
                        f" {n_map_conflict} changed {'peptide is' if n_map_conflict == 1 else 'peptides are'} not drawn because "
                        "an overlapping changed peptide points the other way, so the direction at those residues is ambiguous; "
                        "a button adds them."
                    )
                site_bars = map_df[mutation_site_mask(
                    gene, selected_condition,
                    map_df.rename(columns={"start": "Start position", "end": "End position"})
                )]
                if not site_bars.empty:
                    map_caption += (
                        f" The bars at residues {int(site_bars['start'].min())}–{int(site_bars['end'].max())} report "
                        "the G387R mutation site itself, not a change in PK accessibility."
                    )
                if domains:
                    map_caption += f" Domains below the peptides: {domain_source}."
                elif domains_available:
                    map_caption += " InterPro has no domain annotation for this protein."
                else:
                    map_caption += " The domain annotation could not be loaded from InterPro just now, so the map is shown without domains."
                if n_map_conflict or n_map_ns:
                    caption_col, button_col = st.columns([2.5, 1])
                    with caption_col:
                        st.caption(map_caption)
                    with button_col:      # lower right of the map
                        if n_map_conflict:
                            st.button(
                                "Hide conflicting peptides" if show_conflicts else f"Add conflicting peptides ({n_map_conflict})",
                                key="map_conflict_button", on_click=toggle_map_conflicts,
                                help="Changed peptides that overlap a changed peptide of the opposite direction "
                                     "(sharing at least half of the shorter peptide).",
                                **stretch_kwargs(st.button),
                            )
                        if n_map_ns:
                            st.button(
                                "Hide non-significant peptides" if show_ns else f"Add non-significant peptides ({n_map_ns})",
                                key="map_ns_button", on_click=toggle_map_ns,
                                help="Quantified peptides that do not pass the filter settings in the sidebar.",
                                **stretch_kwargs(st.button),
                            )
                else:
                    st.caption(map_caption)

                if domains:
                    with st.expander(f"Domains of {gene} ({len(domains)})"):
                        quant_start, quant_end = viz_df["start"], viz_df["end"]
                        domain_rows = []
                        for dom in sorted(domains, key=lambda d: (d["start"], d["end"])):
                            overlaps = (quant_start <= dom["end"]) & (quant_end >= dom["start"])
                            domain_rows.append({
                                "Domain": dom["name"],
                                "InterPro": dom["accession"],
                                "Residues": f"{dom['start']}–{dom['end']}",
                                "Peptides quantified": int(overlaps.sum()),
                                "Peptides changed": int((overlaps & viz_df["is_significant"]).sum()),
                                "Of these, conflicting": int((overlaps & map_conflict).sum()),
                            })
                        domain_table = pd.DataFrame(domain_rows)
                        if not domain_table["InterPro"].astype(bool).any():
                            domain_table = domain_table.drop(columns=["InterPro"])
                        if not n_map_conflict:
                            domain_table = domain_table.drop(columns=["Of these, conflicting"])
                        st.dataframe(domain_table, hide_index=True)
                        notes = ["A peptide is counted for a domain when it overlaps the domain by at least one residue."]
                        if n_domain_rows > MAX_DOMAIN_ROWS:
                            notes.append(f"The map shows {MAX_DOMAIN_ROWS} rows of overlapping domains; the table lists all of them.")
                        st.caption(" ".join(notes))

            # --- Abundance Plot ---
            st.markdown("---")
            
            # 1. FORCE ARIAL GLOBALLY
            plt.rcParams.update({
                'font.family': 'sans-serif',
                'font.sans-serif': ['Arial'],
                'axes.unicode_minus': False
            })
            
            prot_abun = abun_df[abun_df["uniprot_id"] == uniprot]

            if not prot_abun.empty:
                # 2. Helper to fetch Data
                # Returns (None, None) when the fraction was not measured for this protein and comparison
                def get_data(suffix):
                    fc_col = f"AvgLog₂({selected_condition}).{suffix}"
                    pval_col = f"AdjPval({selected_condition}).{suffix}"
                    if fc_col not in prot_abun.columns or pd.isna(prot_abun[fc_col].values[0]):
                        return None, None
                    fc = float(prot_abun[fc_col].values[0])

                    pval = 1.0
                    if pval_col in prot_abun.columns and pd.notna(prot_abun[pval_col].values[0]):
                        pval = float(prot_abun[pval_col].values[0])

                    return fc, pval

                fc_sol, p_sol = get_data("soluble")
                fc_pel, p_pel = get_data("pellet")
                fc_tot, p_tot = get_data("total")
                fc_int, p_int = get_data("solubility")

                def fraction_measured(suffix):
                    return f"AvgLog₂({selected_condition}).{suffix}" in prot_abun.columns

                def change_text(fc, pval, up_word, down_word):
                    if fc is None:
                        return "not quantified"
                    stats = f"log₂ = {fc:+.2f}, FDR = " + (f"{pval:.1e}" if pval < 0.001 else f"{pval:.3f}")
                    if abs(fc) >= fc_cutoff and pval <= p_cutoff:
                        return f"**{up_word if fc > 0 else down_word}** ({fold_text(fc)}; {stats})"
                    return f"no change at these cutoffs ({stats})"

                def get_reps(suffix):
                    rep_cols = [c for c in prot_abun.columns
                                if c.startswith(f"Log₂({selected_condition}).replicate") and c.endswith(f".{suffix}")]
                    if not rep_cols:
                        return []
                    rep_values = pd.to_numeric(prot_abun[rep_cols].iloc[0], errors="coerce").dropna()
                    return [float(v) for v in rep_values]

                st.markdown("#### Solubility and Total Abundance Changes")

                if selected_condition == INTERACTION_CONDITION:
                    st.markdown("Solubility and total abundance are not available for the genotype × age interaction. "
                                "Select one of the *Q35 day…/wt day1* or *wt day…/wt day1* comparisons to see them.")
                else:
                    # 3. One strip for the fractions that were measured, with the reading beside it
                    strip_rows = [
                        {"label": label, "fc": fc, "p": p, "reps": get_reps(suffix)}
                        for label, suffix, fc, p in [("Soluble", "soluble", fc_sol, p_sol),
                                                     ("Pellet", "pellet", fc_pel, p_pel),
                                                     ("Total", "total", fc_tot, p_tot)]
                        if fc is not None
                    ]
                    # The chart keeps its own size; the reading sits beside it, or below it in a narrow window.
                    if strip_rows:
                        with plt.rc_context(MAP_FONT):
                            fig_ab = draw_abundance_strip(strip_rows, selected_condition, fc_cutoff, p_cutoff)
                            strip_png = io.BytesIO()
                            fig_ab.savefig(strip_png, format="png", dpi=ABUND_DPI)
                        strip_width = int(round(fig_ab.get_figwidth() * ABUND_PX_PER_IN))
                        plt.close(fig_ab)
                        strip_alt = html.escape(f"Chart of the log2 change of {gene} in the soluble fraction, the pellet fraction "
                                                f"and total abundance ({selected_condition})")
                        strip_html = (f'<img src="data:image/png;base64,{base64.b64encode(strip_png.getvalue()).decode("ascii")}" '
                                      f'alt="{strip_alt}" style="flex:0 0 auto;width:{strip_width}px;max-width:100%;height:auto;">')
                    else:
                        strip_html = ('<div style="flex:0 0 auto;">No solubility or total abundance data for this protein '
                                      'in this comparison.</div>')

                    readings = []
                    if fc_int is not None:
                        readings.append(f"**Solubility of {gene}:** {change_text(fc_int, p_int, 'more soluble', 'more insoluble')}. "
                                        "This value integrates the two fractions as in the study: the pellet change is used when it is "
                                        "significant, otherwise the soluble change. A positive value means more soluble.")
                    elif fc_sol is not None and not fraction_measured("pellet"):
                        readings.append(f"**Soluble fraction of {gene}:** {change_text(fc_sol, p_sol, 'increased', 'decreased')}. "
                                        "The pellet fraction was not analyzed in this comparison.")
                    elif fc_sol is not None or fc_pel is not None:
                        readings.append(f"**Soluble fraction of {gene}:** {change_text(fc_sol, p_sol, 'increased', 'decreased')}. "
                                        f"**Pellet fraction:** {change_text(fc_pel, p_pel, 'increased', 'decreased')}.")
                    readings.append(f"**Total abundance of {gene}:** {change_text(fc_tot, p_tot, 'increased', 'decreased')}.")
                    readings_html = "".join(
                        "<p>" + re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", html.escape(text)) + "</p>" for text in readings
                    )
                    st.markdown(
                        '<div style="display:flex;flex-wrap:wrap;align-items:flex-start;gap:8px 36px;margin-bottom:6px;">'
                        f'{strip_html}<div style="flex:1 1 320px;min-width:260px;">{readings_html}</div></div>',
                        unsafe_allow_html=True,
                    )

                    cutoff_text = f"at least {fold_cutoff_text}, FDR ≤ {p_cutoff:g}"
                    st.caption("Each bar is the mean log₂ change and each point is one biological replicate. A bar is colored when the "
                               f"change passes the filter settings in the sidebar ({cutoff_text}; the dashed lines mark the fold-change "
                               "cutoff): red for an increase and blue for a decrease. FDR is the adjusted P-value. "
                               "Soluble and pellet values are corrected for the change in total abundance, so they show how the "
                               "protein partitions between the fractions: more protein in the pellet, or less in the soluble "
                               "fraction, means the protein has become more insoluble.")

            else:
                st.write("No abundance data available.")

elif page == "Compare":
    # One protein in every comparison: counts, peptide maps on one residue axis, shared peptides and two structures.
    query, _no_condition, fc_cutoff, p_cutoff, color_mode = sidebar_inputs(page)

    if not query:
        st.markdown("<h2 style='text-align: center; color: #19CFE2;'>Compare Stress Conditions</h2>", unsafe_allow_html=True)
        st.info("Type a C. elegans gene name or UniProt ID in the **sidebar** to compare the stress conditions for one protein.")
    else:
        protein, partial_hits = find_protein(query)

        if protein is None:
            st.error(f"No protein found for '{query}'.")
        else:
            uniprot = protein["uniprot_id"]
            gene = protein["gene"]
            show_protein_header(query, protein, partial_hits)

            st.markdown("#### Comparison Across Stress Conditions")
            st.markdown(
                f"This page shows {gene} in all comparisons at once: how many peptides change in each, where they lie "
                "on the sequence, and whether the same regions change under different kinds of stress. "
                "The **Search** tab shows one comparison in detail."
            )

            keep_choice("compare_conditions", list(conditions), valid=conditions)
            chosen = st.multiselect("Comparisons to show:", conditions, key="compare_conditions")
            remember_choice("compare_conditions", list(chosen))
            shown = [c for c in conditions if c in chosen]
            n_shown = len(shown)
            comparisons_word = "comparison" if n_shown == 1 else "comparisons"

            fold_cutoff_text = f"{2 ** fc_cutoff:.3g}-fold"
            cutoff_text = f"at least {fold_cutoff_text}, FDR ≤ {p_cutoff:g}"
            prot_all = df[df["uniprot_id"] == uniprot]
            prot_abun = abun_df[abun_df["uniprot_id"] == uniprot]

            if not shown:
                st.info("Choose at least one comparison in the box above.")
            else:
                # --- Peptides of the protein in each comparison (same rules as on the Search page) ---
                per = {}
                for cond in shown:
                    avg_col = f"AvgLog₂({cond}).conformation"
                    pval_col = f"AdjPval({cond}).conformation"
                    peps = prot_all[prot_all[avg_col].notna() & prot_all[pval_col].notna()].copy()
                    peps["is_sig"] = (peps[avg_col].abs() >= fc_cutoff) & (peps[pval_col] <= p_cutoff)
                    per[cond] = {
                        "avg_col": avg_col, "pval_col": pval_col, "peps": peps,
                        "group": COMPARE_GROUP_LABELS.get(condition_group(cond), cond),
                        "n_quant": len(peps),
                        "n_changed": int(peps["is_sig"].sum()),
                        "n_less": int((peps["is_sig"] & (peps[avg_col] > 0)).sum()),
                        "n_more": int((peps["is_sig"] & (peps[avg_col] < 0)).sum()),
                    }
                # one color scale for all comparisons (used by the fold-change heatmap)
                maxfc = max((float(per[c]["peps"][per[c]["avg_col"]].abs().max()) for c in shown if per[c]["n_quant"]),
                            default=1.0)
                for cond in shown:
                    info = per[cond]
                    info["viz"], _cmap, _norm = build_viz_df(info["peps"], info["avg_col"], info["pval_col"],
                                                             color_mode, maxfc=maxfc)

                with_data = [c for c in shown if per[c]["n_quant"] > 0]
                with_change = [c for c in shown if per[c]["n_changed"] > 0]

                # --- Result in one line ---
                if not with_data:
                    st.info(f"No peptide of {gene} was quantified in the {comparisons_word} shown.")
                elif not with_change:
                    st.info(f"No peptide of {gene} passes the cutoffs ({cutoff_text}) in the {n_shown} {comparisons_word} "
                            "shown. Adjust filters to see changes.")
                else:
                    top = max(with_change, key=lambda c: per[c]["n_changed"])
                    st.success(
                        f"PK accessibility of {gene} changes in **{len(with_change)} of {n_shown}** {comparisons_word} shown "
                        f"({cutoff_text}). The most peptides change in *{top}*: "
                        f"**{per[top]['n_changed']} of {per[top]['n_quant']}** quantified peptides."
                    )

                groups_shown = []
                for cond in shown:
                    if per[cond]["group"] not in groups_shown:
                        groups_shown.append(per[cond]["group"])
                if with_data and 1 < len(groups_shown) < n_shown:      # more than one experiment, and one with several comparisons
                    parts = []
                    for label in groups_shown:
                        members = [c for c in shown if per[c]["group"] == label]
                        hit = sum(1 for c in members if per[c]["n_changed"] > 0)
                        parts.append(f"{label}, {hit} of {len(members)}")
                    st.markdown("**By experiment** (comparisons with changed peptides): " + "; ".join(parts) + ".")

                # --- Summary table: peptide counts and protein-level changes ---
                table_rows = []
                for cond in shown:
                    info = per[cond]
                    table_rows.append({
                        "condition": cond, "group": info["group"],
                        "n_quant": info["n_quant"], "n_changed": info["n_changed"],
                        "n_less": info["n_less"], "n_more": info["n_more"],
                        "soluble": abundance_change(prot_abun, cond, "soluble"),
                        "pellet": abundance_change(prot_abun, cond, "pellet"),
                        "total": abundance_change(prot_abun, cond, "total"),
                        "measured": {s: f"AvgLog₂({cond}).{s}" in abun_df.columns for s in ("soluble", "pellet", "total")},
                    })
                st.markdown(compare_table_html(table_rows, fc_cutoff, p_cutoff), unsafe_allow_html=True)
                table_caption = (
                    f"Peptides: the quantified peptides of {gene} and those that pass the filter settings in the sidebar "
                    f"({cutoff_text}). The small bar shows the less and more PK-accessible peptides of each comparison on one scale. "
                    f"Protein level: change of {gene} in the soluble fraction, in the pellet fraction and in total abundance. "
                    "A bold value with a colored arrow passes the same cutoffs (red for an increase, blue for a decrease); "
                    "– means not measured. Soluble and pellet values are corrected for the change in total abundance. "
                    "Hover over a value to see its log₂ change and FDR."
                )
                if INTERACTION_CONDITION in shown:
                    table_caption += (f" *{INTERACTION_CONDITION}* is the genotype × age interaction: its peptides change with age "
                                      "differently in Q35 animals than in WT animals. It has no protein-level data.")
                st.caption(table_caption)

                pick_col, button_col = columns_bottom([1.6, 2.4])
                with pick_col:
                    detail_condition = st.selectbox("See one comparison in detail:", shown)
                with button_col:
                    st.button("Open on the Search page", key="cmp_open_search", on_click=open_on_search,
                              args=(detail_condition,))

                # --- Peptide maps of the comparisons on one residue axis ---
                with_bars = [c for c in shown if not per[c]["viz"].empty]
                if with_bars:
                    st.markdown("---")
                    st.markdown("#### Peptide Map Across Comparisons")

                    domains, protein_length, domain_source, domains_available = get_protein_domains(uniprot)
                    map_length = int(max(
                        protein_length or 0,
                        max(float(per[c]["viz"]["end"].max()) for c in with_bars),
                        max((d["end"] for d in domains), default=0),
                    ))
                    n_domain_rows = assign_domain_rows(domains)

                    # As on the Search page: peptides with conflicting directions and peptides that do not pass
                    # the cutoffs are left out unless their button has added them
                    n_cmp_conflict = n_cmp_ns = 0
                    for cond in with_bars:
                        viz = per[cond]["viz"]
                        per[cond]["conflict"] = conflicting_direction_mask(viz["start"], viz["end"], viz["log2fc"], viz["is_significant"])
                        n_cmp_conflict += int(per[cond]["conflict"].sum())
                        n_cmp_ns += int((~viz["is_significant"]).sum())
                    show_conflicts = n_cmp_conflict > 0 and bool(st.session_state.get("cmp_show_conflicts", False))
                    show_ns = n_cmp_ns > 0 and bool(st.session_state.get("cmp_show_ns", False))

                    tracks = []
                    n_colored = 0
                    site_rows = []
                    for cond in shown:
                        info = per[cond]
                        if cond in with_bars:
                            bars = info["viz"].assign(conflict=info["conflict"])
                            if not show_conflicts:
                                bars = bars[~bars["conflict"]]
                            if not show_ns:
                                bars = bars[bars["is_significant"]]
                            n_colored += int(bars["is_significant"].sum())
                            at_site = mutation_site_mask(
                                gene, cond, bars.rename(columns={"start": "Start position", "end": "End position"}))
                            if at_site.any():
                                site_rows.append(cond)
                        else:
                            bars = pd.DataFrame(columns=["start", "end", "log2fc", "is_significant", "color", "conflict"])
                        note = ("not quantified" if info["n_quant"] == 0
                                else f"{info['n_changed']} of {info['n_quant']} changed")
                        tracks.append({"condition": cond, "group": info["group"], "note": note,
                                       "n_quant": info["n_quant"], "peptides": bars})

                    with plt.rc_context(MAP_FONT):
                        fig_cmp = draw_compare_map(gene, tracks, domains, n_domain_rows, map_length, fc_cutoff)
                        show_fig_wide(fig_cmp)
                    plt.close(fig_cmp)

                    if color_mode == COLOR_MODE_DIRECTION:
                        key_items = [(PK_LESS_COLOR, "less PK-accessible"), (PK_MORE_COLOR, "more PK-accessible")]
                        if show_ns:
                            key_items.append((PK_NS_COLOR, "not significant"))
                        show_color_key(key_items)
                    elif color_mode == COLOR_MODE_HEATMAP:
                        st.caption("Peptide colors: purple (positive) = less PK-accessible; blue (negative) = more PK-accessible; "
                                   "a stronger color is a larger change, on one color scale for all comparisons; grey = not significant.")
                    else:
                        st.caption("Peptide colors: red = fully tryptic; cyan = semi-tryptic; grey = not significant. "
                                   "A bar pointing up is less PK-accessible and a bar pointing down is more PK-accessible.")

                    cmp_caption = (
                        "Each row is one comparison and each bar is one peptide, drawn at its residues. A bar pointing up is less "
                        "PK-accessible and a bar pointing down is more PK-accessible; the height is the log₂ change, on the same "
                        "scale in every row. Colored bars pass the cutoffs (dashed lines). Bars at the same position in several "
                        "rows are regions that change in several comparisons."
                    )
                    if show_ns:
                        cmp_caption += " The grey bars are the peptides that do not pass the cutoffs."
                    elif n_cmp_ns:
                        cmp_caption += " Peptides that do not pass the cutoffs are not drawn; a button adds them in grey."
                    if n_colored == 0:
                        cmp_caption += " No changed peptide is drawn for this protein at these settings."
                    if show_conflicts:
                        cmp_caption += (
                            f" The {n_cmp_conflict} pale, outlined {'bar is a changed peptide' if n_cmp_conflict == 1 else 'bars are changed peptides'} "
                            "whose direction conflicts with an overlapping changed peptide in the same comparison, so the direction at "
                            "those residues is ambiguous."
                        )
                    elif n_cmp_conflict:
                        cmp_caption += (
                            f" {n_cmp_conflict} changed {'peptide is' if n_cmp_conflict == 1 else 'peptides are'} not drawn (counted over "
                            "all rows) because an overlapping changed peptide in the same comparison points the other way, so the "
                            "direction at those residues is ambiguous; a button adds them."
                        )
                    if INTERACTION_CONDITION in with_bars:
                        cmp_caption += (f" In the *{INTERACTION_CONDITION}* row a bar shows how the change with age differs between "
                                        "Q35 and WT animals (up: less PK-accessible with age in Q35 than in WT).")
                    if site_rows:
                        cmp_caption += (" In the myosin-ts rows, the bars at the G387R mutation site (residues 387–388) report the "
                                        "mutation itself, not a change in PK accessibility.")
                    if domains:
                        cmp_caption += f" Domains below the peptides: {domain_source}."
                    elif domains_available:
                        cmp_caption += " InterPro has no domain annotation for this protein."
                    else:
                        cmp_caption += " The domain annotation could not be loaded from InterPro just now, so the map is shown without domains."

                    if n_cmp_conflict or n_cmp_ns:
                        caption_col, button_col = st.columns([2.5, 1])
                        with caption_col:
                            st.caption(cmp_caption)
                        with button_col:      # lower right of the map
                            if n_cmp_conflict:
                                st.button(
                                    "Hide conflicting peptides" if show_conflicts else f"Add conflicting peptides ({n_cmp_conflict})",
                                    key="cmp_conflict_button", on_click=toggle_compare_conflicts,
                                    help="Changed peptides that overlap a changed peptide of the opposite direction in the same "
                                         "comparison (sharing at least half of the shorter peptide).",
                                    **stretch_kwargs(st.button),
                                )
                            if n_cmp_ns:
                                st.button(
                                    "Hide non-significant peptides" if show_ns else f"Add non-significant peptides ({n_cmp_ns})",
                                    key="cmp_ns_button", on_click=toggle_compare_ns,
                                    help="Quantified peptides that do not pass the filter settings in the sidebar, counted over all rows.",
                                    **stretch_kwargs(st.button),
                                )
                    else:
                        st.caption(cmp_caption)

                    if domains:
                        with st.expander(f"Changed peptides in each domain of {gene} ({len(domains)})"):
                            domain_rows = []
                            for dom in sorted(domains, key=lambda d: (d["start"], d["end"])):
                                row = {"Domain": dom["name"], "Residues": f"{dom['start']}–{dom['end']}"}
                                for cond in with_bars:
                                    viz = per[cond]["viz"]
                                    overlaps = (viz["start"] <= dom["end"]) & (viz["end"] >= dom["start"])
                                    row[cond] = int((overlaps & viz["is_significant"]).sum())
                                domain_rows.append(row)
                            st.dataframe(pd.DataFrame(domain_rows), hide_index=True)
                            notes = ["Number of changed peptides that overlap each domain by at least one residue, in each comparison "
                                     "(peptides with conflicting directions included)."]
                            if len(with_bars) < n_shown:
                                notes.append("Comparisons without a quantified peptide of this protein are left out.")
                            st.caption(" ".join(notes))

                # --- The same peptides across the comparisons ---
                if with_data:
                    st.markdown("---")
                    st.markdown("#### Peptides Across Comparisons")

                    quantified = pd.DataFrame({c: prot_all[per[c]["avg_col"]].notna() & prot_all[per[c]["pval_col"]].notna()
                                               for c in shown})
                    values = pd.DataFrame({c: prot_all[per[c]["avg_col"]].astype(float).where(quantified[c]) for c in shown})
                    changed = pd.DataFrame({c: quantified[c] & (values[c].abs() >= fc_cutoff)
                                               & (prot_all[per[c]["pval_col"]] <= p_cutoff) for c in shown})
                    at_site = pd.DataFrame({c: mutation_site_mask(gene, c, prot_all) for c in shown})
                    read = changed & ~at_site                    # changes that report PK accessibility
                    n_in = read.sum(axis=1)
                    n_any = int((n_in >= 1).sum())
                    n_multi = int((n_in >= 2).sum())

                    def residue_text(idx):
                        return f"{int(prot_all.loc[idx, 'Start position'])}–{int(prot_all.loc[idx, 'End position'])}"

                    if n_any == 0:
                        st.markdown(f"No peptide of {gene} passes the cutoffs in the {comparisons_word} shown.")
                    elif n_shown == 1:
                        st.markdown(f"**{n_any}** {'peptide' if n_any == 1 else 'peptides'} of {gene} "
                                    f"{'passes' if n_any == 1 else 'pass'} the cutoffs in *{shown[0]}*. Choose more comparisons "
                                    "above to see which peptides change in several of them.")
                    else:
                        st.markdown(
                            f"**{n_any}** {'peptide' if n_any == 1 else 'peptides'} of {gene} "
                            f"{'passes' if n_any == 1 else 'pass'} the cutoffs in at least one of the {n_shown} comparisons shown, "
                            f"and **{n_multi}** in two or more."
                        )
                        if n_multi:
                            strength = values.where(read).abs().mean(axis=1)
                            ranked = (pd.DataFrame({"n": n_in, "strength": strength})[n_in >= 2]
                                      .sort_values(["n", "strength"], ascending=False).head(3))
                            top_text = "; ".join(f"residues {residue_text(i)} ({int(r['n'])} comparisons)" for i, r in ranked.iterrows())
                            st.markdown(f"**Changed in the most comparisons:** {top_text}.")

                            # Direction, among the comparisons of two states (the interaction is a difference between two changes)
                            state_cols = [c for c in shown if c != INTERACTION_CONDITION]
                            sign = np.sign(values[state_cols].where(read[state_cols]))
                            n_state = read[state_cols].sum(axis=1)
                            opposite = (sign > 0).any(axis=1) & (sign < 0).any(axis=1)
                            n_opposite = int(opposite.sum())
                            left_out = (f" *{INTERACTION_CONDITION}* is left out here, because it is a difference between two changes."
                                        if INTERACTION_CONDITION in shown else "")
                            if n_opposite:
                                example = strength[opposite].sort_values(ascending=False).index[0]
                                less_in = [c for c in state_cols if sign.loc[example, c] > 0]
                                more_in = [c for c in state_cols if sign.loc[example, c] < 0]
                                st.markdown(
                                    f"**Direction:** {n_opposite} {'peptide changes' if n_opposite == 1 else 'peptides change'} in "
                                    f"opposite directions in different comparisons, for example residues {residue_text(example)}: "
                                    f"less PK-accessible in *{less_in[0]}* and more PK-accessible in *{more_in[0]}*.{left_out}"
                                )
                            elif int((n_state >= 2).sum()):
                                st.markdown("**Direction:** every peptide that changes in more than one comparison changes in the "
                                            f"same direction in each of them.{left_out}")

                    in_table = changed.any(axis=1)
                    if in_table.any():
                        sub = prot_all[in_table].sort_values(["Start position", "End position"])
                        with st.expander(f"Peptides changed in at least one comparison ({len(sub)})"):
                            matrix = pd.DataFrame({
                                "Residues": [f"{int(s)}–{int(e)}" for s, e in zip(sub["Start position"], sub["End position"])],
                                "Peptide": sub["Peptide sequence"].astype(str).tolist(),
                                "Type": ["fully tryptic" if str(t).lower().startswith("full") else "semi-tryptic" for t in sub["Peptide type"]],
                                "Changed in": changed.loc[sub.index].sum(axis=1).astype(int).tolist(),
                            })
                            for cond in shown:      # text, so that a peptide that was not quantified leaves its cell empty
                                matrix[cond] = ["" if pd.isna(v) else f"{v:+.2f}" for v in values.loc[sub.index, cond]]
                            site_any = at_site.loc[sub.index].any(axis=1).tolist()
                            if any(site_any):
                                matrix["Note"] = ["G387R site (trypsin cleavage) in the myosin-ts comparisons" if flag else ""
                                                  for flag in site_any]
                            cell_passes = changed.loc[sub.index, shown].values
                            cell_values = values.loc[sub.index, shown].values

                            def cell_colors(block):
                                css = pd.DataFrame("", index=block.index, columns=block.columns)
                                for i in range(block.shape[0]):
                                    for j in range(block.shape[1]):
                                        if cell_passes[i, j]:
                                            tint = "#DECCE4" if cell_values[i, j] > 0 else "#BFEBFB"
                                            css.iat[i, j] = f"background-color: {tint}; color: #222222"
                                        elif not np.isnan(cell_values[i, j]):
                                            css.iat[i, j] = "color: #8C8C8C"
                                return css

                            try:
                                st.dataframe(matrix.style.apply(cell_colors, axis=None, subset=shown), hide_index=True)
                            except Exception:      # without the styling: plain numbers
                                st.dataframe(matrix, hide_index=True)
                            st.caption(
                                "Log₂ change of each peptide in each comparison (positive = less PK-accessible, negative = more "
                                "PK-accessible). A colored cell passes the cutoffs: purple for less and blue for more PK-accessible. "
                                "Grey numbers do not pass them, and an empty cell means that the peptide was not quantified in that "
                                "comparison. The dots flank the peptide: the residue before the first dot and after the last dot are "
                                "its neighbors in the protein."
                            )

                # --- Two comparisons on the structure, side by side ---
                if len(with_bars) >= 2 and with_change:
                    st.markdown("---")
                    st.markdown("#### Structures Side by Side")

                    ranked_pair = sorted(sorted(with_bars, key=lambda c: -per[c]["n_changed"])[:2], key=with_bars.index)
                    pair_owner = (uniprot, tuple(with_bars))
                    if st.session_state.get("cmp_pair_for") != pair_owner:      # new protein or new set of comparisons
                        st.session_state["cmp_pair_for"] = pair_owner
                        for side_key, default in zip(("cmp_left", "cmp_right"), ranked_pair):
                            st.session_state[side_key] = default
                            remember_choice(side_key, default)
                    keep_choice("cmp_left", ranked_pair[0], valid=with_bars)
                    keep_choice("cmp_right", ranked_pair[1], valid=with_bars)
                    left_col, right_col = st.columns(2)
                    with left_col:
                        left_condition = st.selectbox("Left structure:", with_bars, key="cmp_left")
                    with right_col:
                        right_condition = st.selectbox("Right structure:", with_bars, key="cmp_right")
                    remember_choice("cmp_left", left_condition)
                    remember_choice("cmp_right", right_condition)

                    structure_text, model_url, file_format, error_msg = download_structure(uniprot)
                    if structure_text is None:
                        st.error("No AlphaFold model available.")
                    else:
                        panels = []
                        for cond in (left_condition, right_condition):
                            viz = per[cond]["viz"]
                            sig_viz = viz[viz["is_significant"]]
                            panels.append({
                                "title": cond,
                                "note": f"{per[cond]['n_changed']} of {per[cond]['n_quant']} peptides changed",
                                "peptides": [
                                    {"start": r["start"], "end": r["end"], "color": r["color"],
                                     "label": f"{int(r['start'])}–{int(r['end'])}: {fold_text(r['log2fc'])} "
                                              f"{'less' if r['log2fc'] > 0 else 'more'} accessible"}
                                    for _, r in sig_viz.iterrows()
                                ],
                            })
                        show_html(render_structure_pair(structure_text, file_format, panels), 480)

                        if color_mode == COLOR_MODE_DIRECTION:
                            show_color_key([(PK_LESS_COLOR, "less PK-accessible"), (PK_MORE_COLOR, "more PK-accessible")])
                        elif color_mode == COLOR_MODE_HEATMAP:
                            st.caption("Peptide colors: purple = less PK-accessible; blue = more PK-accessible; a stronger color is "
                                       "a larger change, on one color scale for both structures.")
                        else:
                            st.caption("Peptide colors: red = fully tryptic; cyan = semi-tryptic. The direction of change is shown in the map above.")
                        st.caption(
                            "The AlphaFold model of the protein, colored with the changed peptides of two comparisons. Drag one "
                            "structure to rotate both, scroll to zoom, and hover over a colored region to see the peptide. "
                            "Choose the comparisons in the two boxes above the structures."
                        )

                # --- Explanations ---
                with st.expander("About the comparisons shown"):
                    for cond in shown:
                        st.markdown(f"**{cond}.** {describe_condition(cond)}")

                with st.expander("How to read this page"):
                    replicate_notes = []
                    for cond in conditions:
                        label = COMPARE_GROUP_LABELS.get(condition_group(cond), cond)
                        n_rep = replicate_count(cond)
                        if n_rep and label not in [g for g, _n in replicate_notes]:
                            replicate_notes.append((label, n_rep))
                    replicate_text = ", ".join(f"{label} {n_rep}" for label, n_rep in replicate_notes)
                    st.markdown(f"""
- **Same cutoffs everywhere.** Every comparison is read with the filter settings in the sidebar, so the counts on this page are the counts the **Search** page shows for each comparison.
- **A region that changes in several comparisons** is a recurrent site of change. When those comparisons come from different experiments (aging, polyQ, myosin-ts), the region responds to more than one kind of stress. A region that changes in one comparison only is specific to it at these cutoffs.
- **No change is not proof of no difference.** The comparisons have different numbers of biological replicates ({replicate_text}), so the power to detect a change differs. A peptide that does not pass the cutoffs in one comparison may still move in the same direction there; add the non-significant peptides to the map, or open the peptide table, to check.
- **Not every peptide is quantified in every comparison.** An empty row in the map or an empty cell in the table means not quantified, which is different from unchanged.
- **Solubility and abundance** are measured for the whole protein. The pellet fraction was not analyzed for myosin-ts, and the genotype × age interaction has no protein-level data.
""")

                with st.expander("How to read a change in PK accessibility"):
                    st.markdown(DIRECTION_HELP)

elif page == "PN Machinery":
    # The structural models of the study, colored with the PK-accessibility changes of one comparison.
    _no_query, selected_condition, fc_cutoff, p_cutoff, color_mode = sidebar_inputs(page)

    st.markdown("### PN Machinery")
    st.markdown(
        "The proteostasis network (PN) machinery of the study on the structures used in the manuscript: HSP90, TRiC, the 26S proteasome "
        "and the collided ribosome. Each structure is colored with the peptides that change in PK accessibility in the "
        "comparison chosen in the sidebar. The structures are human; every *C. elegans* subunit is placed on its human "
        "orthologue by sequence alignment."
    )

    cx_signature = complex_signature()
    cx_index = load_complex_index(cx_signature)
    if not cx_index:
        st.error("The structure files of the complexes were not found (folder 'complexes').")
    else:
        groups = [g for g in COMPLEX_GROUPS if any(e["group"] == g for e in cx_index)]
        keep_choice("cx_group", groups[0], valid=groups)
        group_col, model_col, view_col = st.columns([1, 2, 1])
        with group_col:
            cx_group = st.selectbox("Machine:", groups, key="cx_group")
        remember_choice("cx_group", cx_group)
        entries = {e["id"]: e for e in cx_index if e["group"] == cx_group}
        if st.session_state.get("cx_model") not in entries:          # first visit, or another machine was chosen
            kept_model = st.session_state.get("kept_cx_model_" + cx_group)
            st.session_state["cx_model"] = kept_model if kept_model in entries else next(iter(entries))
        with model_col:
            cx_id = st.selectbox("Model:", list(entries), key="cx_model",
                                 format_func=lambda i: f"{entries[i]['name']} (PDB {entries[i]['pdb']})")
        remember_choice("cx_model_" + cx_group, cx_id)
        entry = entries[cx_id]
        keep_choice("cx_view", VIEW_FIGURE, valid=[VIEW_FIGURE, VIEW_RIBBON])
        with view_col:
            cx_view = st.selectbox(
                "View:", [VIEW_FIGURE, VIEW_RIBBON], key="cx_view",
                help="As in Figure 2: transparent surface with the ribbon inside and opaque patches for the changed peptides "
                     "(the ribosome as atoms), loaded from the RCSB PDB. Ribbons: a light backbone view that opens at once.",
            )
        remember_choice("cx_view", cx_view)
        figure_view = cx_view == VIEW_FIGURE

        citation = entry.get("citation") or {}
        source_bits = [f"PDB [{entry['pdb']}](https://www.rcsb.org/structure/{entry['pdb']})"]
        if entry.get("resolution"):
            source_bits.append(f"{entry['resolution']:g} Å")
        if citation.get("first_author"):
            author = str(citation["first_author"]).split(",")[0]
            reference = f"{author} et al., {citation.get('journal', '')} {citation.get('year', '')}".strip()
            if citation.get("doi"):
                reference = f"[{reference}](https://doi.org/{citation['doi']})"
            source_bits.append(reference)
        st.markdown(f"**{entry['name']}.** {entry['summary']} {'; '.join(source_bits)}. In the study: {entry['used_in']}.")

        structure_text, cx_chains = load_complex(cx_id, cx_signature)

        # --- Peptides of every C. elegans subunit of this model in the chosen comparison (rules of the Search page) ---
        avg_col = f"AvgLog₂({selected_condition}).conformation"
        pval_col = f"AdjPval({selected_condition}).conformation"
        pos_label, neg_label = direction_labels(selected_condition)
        fold_cutoff_text = f"{2 ** fc_cutoff:.3g}-fold"

        subunits = {}          # accession -> the subunit, its chains and its peptides
        for chain in cx_chains:
            for w in chain["worm"]:
                sub = subunits.setdefault(w["uniprot"], {
                    "gene": w["gene"], "uniprot": w["uniprot"], "human": chain["human"], "label": chain["label"],
                    "module": chain["module"], "role": chain["role"], "identity": w["identity"], "chains": [], "maps": [],
                })
                sub["chains"].append(chain["id"])
                sub["maps"].append((chain["id"], w["seg"]))
        all_values = []
        model_rows = df[df["uniprot_id"].isin(list(subunits))]
        rows_by_protein = dict(tuple(model_rows.groupby("uniprot_id", sort=False)))
        for acc, sub in subunits.items():
            prot_all = rows_by_protein.get(acc, model_rows.iloc[0:0])
            peps = prot_all[prot_all[avg_col].notna() & prot_all[pval_col].notna()].copy()
            peps["is_sig"] = (peps[avg_col].abs() >= fc_cutoff) & (peps[pval_col] <= p_cutoff)
            sub["peps"] = peps
            sub["n_all"] = len(prot_all)
            sub["n_quant"] = len(peps)
            sub["n_changed"] = int(peps["is_sig"].sum())
            sub["n_less"] = int((peps["is_sig"] & (peps[avg_col] > 0)).sum())
            sub["n_more"] = int((peps["is_sig"] & (peps[avg_col] < 0)).sum())
            all_values.extend(peps.loc[peps["is_sig"], avg_col].abs().tolist())
        maxfc = max(all_values, default=1.0) or 1.0
        heat_cmap = mcolors.LinearSegmentedColormap.from_list("pk_accessibility", [PK_MORE_COLOR, PK_GRADIENT_MID, PK_LESS_COLOR])
        heat_norm = mcolors.TwoSlopeNorm(vmin=-maxfc, vcenter=0, vmax=maxfc)

        # --- Color of every residue of the structure that a changed peptide covers ---
        res_code, res_value, res_semi = {}, {}, {}       # chain -> {residue of the structure: direction, largest change, type}
        chain_info = {}        # chain -> name, C. elegans numbering and changed peptides for the hover text
        tooltip_chains = []    # the same for the view "As in Figure 2": a text per chain ...
        tooltip_peptides = {}  # ... and, per residue of a chain, the changed peptides that cover it
        for chain in cx_chains:
            if chain["kind"] != "protein":
                continue
            title = chain["label"] or chain["human"] or "chain"
            if chain["worm"]:
                title += " / " + ", ".join(dict.fromkeys(w["gene"] for w in chain["worm"]))
            if chain["copy"]:
                title += f" ({chain['copy']} ribosome)"
            chain_info[chain["id"]] = {"t": f"{title} · chain {chain['id']}", "w": []}
            tooltip_chains.append({"auth_asym_id": chain["id"], "tooltip": title})
        for acc, sub in subunits.items():
            peps = sub["peps"]
            length = int(max(peps["End position"].max() if len(peps) else 0,
                             max((s[1] + s[2] for _cid, seg in sub["maps"] for s in seg), default=0)))
            direction, value, semi = residue_change(peps, avg_col, length)
            changed = peps[peps["is_sig"]]
            starts = changed["Start position"].astype(int).values
            ends = changed["End position"].astype(int).values
            labels = [
                f"{int(s)}–{int(e)}: {fold_text(v)} {'less' if v > 0 else 'more'} accessible"
                for s, e, v in zip(changed["Start position"], changed["End position"], changed[avg_col])
            ]
            hover_peptides = [[int(s), int(e), text] for s, e, text in zip(starts, ends, labels)]
            present = np.zeros(len(direction), dtype=bool)       # residues of the protein that exist in this structure
            for chain_id, seg in sub["maps"]:
                codes = res_code.setdefault(chain_id, {})
                values = res_value.setdefault(chain_id, {})
                semis = res_semi.setdefault(chain_id, {})
                for auth_start, worm_start, n in seg:
                    lo, hi = worm_start, min(worm_start + n, len(direction))
                    if hi <= lo:
                        continue
                    present[lo:hi] = True
                    for k in np.flatnonzero(direction[lo:hi]):
                        wpos = lo + int(k)
                        auth = auth_start + (wpos - worm_start)
                        # a chain can stand for two C. elegans paralogues: their changes are combined per residue
                        codes[auth] = codes.get(auth, 0) | int(direction[wpos])
                        if abs(value[wpos]) > abs(values.get(auth, 0.0)):
                            values[auth] = float(value[wpos])
                            semis[auth] = bool(semi[wpos])
                info = chain_info.get(chain_id)
                if info is not None:                             # hover text: numbering and changed peptides of each subunit
                    info["w"].append([sub["gene"], seg, hover_peptides])
                texts = tooltip_peptides.setdefault(chain_id, {})
                for pep_start, pep_end, pep_text in hover_peptides:
                    for auth_start, worm_start, n in seg:        # residues of the structure that this peptide covers
                        lo, hi = max(pep_start, worm_start), min(pep_end, worm_start + n - 1)
                        for auth in range(auth_start + lo - worm_start, auth_start + hi - worm_start + 1):
                            texts.setdefault(auth, []).append(f"{sub['gene']} {pep_text}")
            sub["n_on_model"] = int(sum(present[s:e + 1].any() for s, e in zip(starts, ends)))
        paint_js = {}          # chain -> [[color, [residue numbers]], ...]
        n_both_residues = 0
        for chain_id, codes in res_code.items():
            groups_by_color = {}
            for auth, code in codes.items():
                if code == 3:
                    color = PK_BOTH_COLOR
                    n_both_residues += 1
                elif color_mode == COLOR_MODE_HEATMAP:
                    color = mcolors.to_hex(heat_cmap(heat_norm(res_value[chain_id][auth])))
                elif color_mode == COLOR_MODE_TYPE:
                    color = TYPE_SEMI_COLOR if res_semi[chain_id][auth] else TYPE_FULL_COLOR
                else:
                    color = PK_LESS_COLOR if code == 1 else PK_MORE_COLOR
                groups_by_color.setdefault(color, []).append(auth)
            if groups_by_color:
                paint_js[chain_id] = [[color, sorted(resi)] for color, resi in groups_by_color.items()]

        # --- Result in one line ---
        machine = [s for s in subunits.values()]
        n_sub = len(machine)
        n_sub_changed = sum(1 for s in machine if s["n_changed"] > 0)
        n_changed = sum(s["n_changed"] for s in machine)
        n_less = sum(s["n_less"] for s in machine)
        n_more = sum(s["n_more"] for s in machine)
        n_quant = sum(s["n_quant"] for s in machine)
        n_on_model = sum(s.get("n_on_model", 0) for s in machine)
        subunit_word = "protein" if n_sub == 1 else "proteins"
        if n_quant == 0:
            st.info(f"No peptide of the {n_sub} *C. elegans* {subunit_word} of this model was quantified in *{selected_condition}*.")
        elif n_changed == 0:
            st.info(f"No peptide of the {n_sub} *C. elegans* {subunit_word} of this model passes the cutoffs in *{selected_condition}* "
                    f"({n_quant:,} peptides quantified). Adjust filters to see changes.")
        else:
            st.success(
                f"In *{selected_condition}*, **{n_changed} of {n_quant:,}** quantified peptides from **{n_sub_changed} of {n_sub}** "
                f"*C. elegans* {subunit_word} of this model change in PK accessibility (at least {fold_cutoff_text}, FDR ≤ {p_cutoff:g}): "
                f"**{n_less}** {pos_label} and **{n_more}** {neg_label}. "
                f"{n_on_model} of the {n_changed} lie on residues that are present in this structure and are colored."
            )

        if 0 < n_sub <= 10:
            # Models with few C. elegans proteins: each protein with its count, so that one without a change is seen too
            per_protein = []
            for s in machine:
                count = f"{s['n_changed']} of {s['n_quant']}"
                per_protein.append(f"{s['gene']} ({s['label'] or s['human']}) " + (f"**{count}**" if s["n_changed"] else count))
            st.markdown("Changed of quantified peptides, by *C. elegans* protein: " + " · ".join(per_protein))

        # --- The structure ---
        # On the large machines a colored ribbon alone is hard to see, so each changed residue also gets a small sphere
        n_residues = entry.get("n_protein_residues", 0)
        mark_radius = 0.0 if n_residues < 3500 else (1.7 if n_residues < 10000 else 2.1)
        if not entry.get("view_chimerax"):
            view_note = ""
        elif entry.get("view_from"):         # superposed on the model of the figure, so the states can be compared
            view_note = f"Same viewing direction as PDB {entry['view_from']} (the model of the figure in the study)"
        else:
            view_note = "Orientation of the figure in the study"
        if figure_view:
            figure_chains = [
                {"id": c["id"], "kind": c["kind"], "legend": c["legend"], "color": FIGURE_COLORS.get(c["legend"], c["color"])}
                for c in cx_chains
            ]
            # one hover row per run of residues with the same changed peptides (a residue can lie in several)
            tooltip_patches = []
            for chain_id, texts in tooltip_peptides.items():
                by_text = {}
                for auth, lines in texts.items():
                    by_text.setdefault(" · ".join(dict.fromkeys(lines)), []).append(auth)
                for text, residues in by_text.items():
                    for first, last in residue_ranges(residues):
                        tooltip_patches.append({"auth_asym_id": chain_id, "beg_auth_seq_id": first, "end_auth_seq_id": last,
                                                "tooltip": "Changed: " + text})
            scene = figure_scene(entry["pdb"], figure_chains, paint_js, entry.get("style", "cartoon"),
                                 [tooltip_chains, tooltip_patches], n_residues,
                                 FIGURE_GHOST_OPACITY_MACHINE.get(cx_group, FIGURE_GHOST_OPACITY))
            show_html(render_figure_viewer(scene, entry.get("view_chimerax"), view_note, FIGURE_FIT.get(cx_group, 0.9), height=620,
                                           look="atoms", ghost=entry.get("style") != "beads"), 640)
        else:
            # every machine opens as ribbons here (the ribosome too); the button in the viewer switches to beads
            show_html(render_complex_viewer(
                structure_text.replace("</", "<\\/"), chain_info, paint_js, "cartoon", entry.get("view_chimerax"),
                height=620, mark=mark_radius, note=view_note, zoom=1.3 if cx_group == "Ribosome" else 1.0,
            ), 640)

        legend_worm = {}       # legend entry -> C. elegans proteins of its chains
        for chain in cx_chains:
            if chain["kind"] == "protein":
                legend_worm.setdefault(chain["legend"], []).append([w["gene"] for w in chain["worm"]])

        def legend_label(name):
            per_chain = legend_worm.get(name, [])
            genes = list(dict.fromkeys(g for chain_genes in per_chain for g in chain_genes))
            same_name = [g for g in genes if g.replace("-", "").upper() == name.replace("-", "").replace(" ", "").upper()]
            if per_chain and all(per_chain) and 1 <= len(genes) <= 2 and not same_name:
                return f"{name} / {', '.join(genes)}"
            return name                                  # no orthologue in the data, many of them, or the same name (CCT1 and CCT-1)

        def legend_color(name, color):
            """Color of a legend entry as the chosen view draws it."""
            if figure_view:
                drawn = FIGURE_COLORS.get(name, color)
                return drawn if entry.get("style") == "beads" or name == "substrate" else soften_color(drawn, 0.5)
            return color if name in ("rRNA", "tRNA and mRNA") else soften_color(color)

        legend_has_worm = any(legend_label(name) != name for name, _color in entry.get("legend", []))
        legend_groups = {}     # drawn color -> names (the ribosome of Figure 2 has one color for the 60S proteins and the RNA)
        for name, color in entry.get("legend", []):
            legend_groups.setdefault(legend_color(name, color), []).append(legend_label(name))
        legend_items = "".join(
            f'<span style="white-space:nowrap;margin-right:16px;"><span style="display:inline-block;width:11px;height:11px;'
            f'border-radius:2px;background:{drawn};border:1px solid rgba(0,0,0,0.18);margin-right:6px;vertical-align:-1px;"></span>'
            f'{html.escape(", ".join(names))}</span>'
            for drawn, names in legend_groups.items()
        )
        st.markdown(
            '<div style="font-family:Arial,Helvetica,sans-serif;font-size:14px;color:rgba(49,51,63,0.6);margin:2px 0 4px 0;">'
            f'<span style="margin-right:10px;">Structure{" (human / <i>C. elegans</i>)" if legend_has_worm else ""}:</span>{legend_items}</div>',
            unsafe_allow_html=True,
        )
        if color_mode == COLOR_MODE_HEATMAP:
            st.caption(f"Peptide colors: purple = {pos_label}; blue = {neg_label}; a stronger color is a larger change. "
                       "Dark grey = residues covered by changed peptides of both directions.")
        elif color_mode == COLOR_MODE_TYPE:
            st.caption("Peptide colors: red = fully tryptic; cyan = semi-tryptic. Dark grey = residues covered by changed peptides "
                       "of both directions.")
        else:
            key_items = [(PK_LESS_COLOR, pos_label), (PK_MORE_COLOR, neg_label)]
            if n_both_residues:
                key_items.append((PK_BOTH_COLOR, "both directions (overlapping peptides)"))
            show_color_key(key_items)
        if figure_view:
            drawn_as = ("all atoms, colored by subunit, with the changed peptides colored on the atoms"
                        if entry.get("style") == "beads" else
                        "a transparent surface tinted by chain with the ribbon inside, and opaque patches for the changed peptides")
            st.caption(
                f"Drag to rotate and scroll to zoom. The structure is drawn as in Figure 2 of the study: {drawn_as}. Hover over a "
                "colored patch to see its subunit and the changed peptide" + (
                    "; the button in the viewer lets the pointer reach the faint surfaces too, which names the subunit anywhere. "
                    if entry.get("style") != "beads" else ". ") + "The structure is loaded from the RCSB PDB when the page opens, "
                "which takes a few seconds for the large machines; the Ribbons view opens at once and also gives the residue numbers "
                "of the C. elegans proteins. Colored residues belong to peptides that pass the filter settings in the sidebar; every "
                "copy of a subunit is colored. Residues that are not modelled in the structure, or have no aligned residue in the "
                "human orthologue, cannot be shown."
            )
        else:
            st.caption(
                "Drag to rotate, scroll to zoom, and hover over a residue to see the subunit, the residue number in the structure and "
                "in the C. elegans protein, and the changed peptides there. The buttons in the viewer switch between cartoon and "
                "beads and reset the view. Colored residues belong to peptides that pass the filter settings in the sidebar; every "
                "copy of a subunit in the structure is colored. Residues that are not modelled in the structure, or have no "
                "aligned residue in the human orthologue, cannot be shown."
            )

        # --- Subunits of this model ---
        st.markdown("---")
        st.markdown("#### Subunits in This Model")
        if machine:
            subunit_rows = []
            for sub in sorted(machine, key=lambda s: (s["module"], s["human"], s["gene"])):
                subunit_rows.append({
                    "C. elegans protein": sub["gene"],
                    "UniProt": sub["uniprot"],
                    "Human orthologue": sub["human"] if sub["label"] in ("", sub["human"]) else f"{sub['label']} ({sub['human']})",
                    "Part": sub["module"],
                    "Chains": ", ".join(sub["chains"]),
                    "Identity (%)": round(float(sub["identity"]), 1),
                    "Quantified": sub["n_quant"],
                    "Changed": sub["n_changed"],
                    "Less": sub["n_less"],
                    "More": sub["n_more"],
                    "On the structure": sub.get("n_on_model", 0),
                })
            st.dataframe(pd.DataFrame(subunit_rows), hide_index=True)
            st.caption(
                f"Quantified, Changed, Less and More: the peptide counts of the Search page for each protein in "
                f"*{selected_condition}* (less or more PK-accessible). On the structure: changed peptides with at least one "
                "residue that is present in this model. Identity: identical residues among the aligned positions of the "
                "C. elegans protein and its human orthologue."
            )
            pick_col, button_col = columns_bottom([1.6, 2.4])
            with pick_col:
                detail_acc = st.selectbox(
                    "See one subunit in detail:", [s["uniprot"] for s in sorted(machine, key=lambda s: s["gene"])],
                    format_func=lambda a: f"{subunits[a]['gene']} ({a})",
                )
            with button_col:
                st.button("Open on the Search page", key="cx_open_search", on_click=open_protein_on_search, args=(detail_acc,))
        else:
            st.markdown("This model has no chain with a *C. elegans* orthologue in the data.")

        # --- Orthologue mapping ---
        orthologs = load_orthologs(cx_signature)
        group_pairs = [p for p in orthologs["pairs"] if p["group"] == cx_group]
        with st.expander(f"Orthologue mapping between C. elegans and human: {cx_group} ({len(group_pairs)} pairs)"):
            st.markdown(
                "No *C. elegans* structure exists for these complexes, so each *C. elegans* subunit is assigned to its human "
                "counterpart and its residue positions are transferred by pairwise global alignment (BLOSUM62). The table "
                "lists every pair used on this page."
            )
            ortholog_table = pd.DataFrame([{
                "C. elegans protein": p["worm_gene"],
                "UniProt": p["worm_uniprot"],
                "Length": p["worm_length"],
                "Human orthologue": p["human_gene"],
                "Human UniProt": p["human_uniprot"],
                "Human length": p["human_length"],
                "Aligned": p["aligned"],
                "Identity (%)": p["identity_pct"],
                "Peptides in the data": p["peptides_in_table"],
                "Models": ", ".join(p["models"]),
                "Human protein": p["human_protein"],
                "Assignment": p["source"],
            } for p in group_pairs])
            st.dataframe(ortholog_table, hide_index=True)
            st.caption("Aligned: residue pairs in the alignment. Identity: identical residues among them. Peptides in the data: "
                       "peptides of the C. elegans protein in the table of the study. Models: PDB entries on this page that contain the "
                       "subunit. Assignment: pairs of the subunit tables of the study, or pairs added for this page (the "
                       "co-chaperones HSP70 and HOP of the client-loading complex).")

            if group_pairs:
                pair_keys = [f"{p['worm_uniprot']}|{p['human_gene']}" for p in group_pairs]
                pair_names = {f"{p['worm_uniprot']}|{p['human_gene']}": p for p in group_pairs}
                number_col, residue_col = st.columns([2, 1])
                with number_col:
                    pair_key = st.selectbox("Residue numbering of one pair:", pair_keys,
                                            format_func=lambda k: f"{pair_names[k]['worm_gene']} ({pair_names[k]['worm_uniprot']}) ↔ "
                                                                  f"human {pair_names[k]['human_gene']} ({pair_names[k]['human_uniprot']})")
                pair = orthologs["alignments"].get(pair_key)
                chosen = pair_names[pair_key]
                if pair:
                    with residue_col:
                        worm_residue = st.number_input("C. elegans residue:", min_value=1, max_value=int(chosen["worm_length"]), value=1, step=1)
                    human_residue = None
                    for w0, h0, n in pair["seg"]:
                        if w0 <= worm_residue < w0 + n:
                            human_residue = h0 + (worm_residue - w0)
                            break
                    worm_aa = pair["worm_seq"][int(worm_residue) - 1]
                    if human_residue is None:
                        st.markdown(f"{chosen['worm_gene']} **{worm_aa}{int(worm_residue)}** has no aligned residue in human {chosen['human_gene']}.")
                    else:
                        human_aa = pair["human_seq"][human_residue - 1]
                        st.markdown(f"{chosen['worm_gene']} **{worm_aa}{int(worm_residue)}** ↔ human {chosen['human_gene']} "
                                    f"**{human_aa}{human_residue}**" + (" (identical residue)." if worm_aa == human_aa else "."))
                    st.code(alignment_text(pair, chosen["worm_gene"], chosen["human_gene"]), language=None)
                    st.caption("Upper line: C. elegans protein; lower line: human orthologue; | marks identical residues. "
                               "Numbers are positions in the UniProt sequences.")

        with st.expander("How the data are placed on the structures"):
            st.markdown("""
- **Structures.** The models are the PDB entries named in the manuscript. The view "As in Figure 2" loads the full entry from the RCSB PDB and draws it with the Mol* viewer by the recipe of the figure: for HSP90, TRiC and the proteasome a molecular surface with the ribbon inside, both 85% transparent and tinted by chain, and for the ribosome all atoms. The Ribbons view draws only the protein backbone of every chain (and the RNA backbone of the ribosomes) from a small file of the site.
- **Orthologues.** Each *C. elegans* subunit is assigned to its human counterpart, and residue positions are transferred by pairwise global alignment with the BLOSUM62 matrix, as in the study.
- **Residue numbers.** The residue numbering of every chain was checked against the UniProt sequence of the human protein, and offsets were corrected (for example the propeptides of the proteasome β subunits).
- **What is colored.** Every residue of the structure that corresponds to a residue of a changed peptide. A changed peptide is not shown when its residues are missing from the model or have no aligned residue in the human orthologue. Residues covered by changed peptides of both directions are dark grey. In the Ribbons view of TRiC and the proteasome, each colored residue also carries a small sphere so that it can be seen on the large structure.
- **Orientation.** The models of the figures open in the orientation of the figures. The other states of a machine were superposed on the model of the figure (HSP90 dimer, one TRiC ring, the 20S core particle, the ribosomal proteins) and open in the same viewing direction, so that states can be compared.
- **Copies.** When a structure contains several copies of a subunit (the two rings of TRiC and of the core particle, the two ribosomes of the disome), every copy is colored, because the data are averages over all copies of the protein in the animal.
- **Other chains.** Clients, substrates, ubiquitin, collision sensors and RNA are shown for orientation and are not colored. Co-chaperones (p23, HSP70 and HOP) are colored with the data of their *C. elegans* orthologues.
- **Keep in mind.** PK accessibility is measured in native lysates of *C. elegans*; the structures are human complexes in one defined state. A changed peptide on a structure shows where the change lies, not which state the protein is in.
- Sequences and accessions are from UniProt, and structures from the RCSB Protein Data Bank.
""")

# ============================================================
# FOOTER / CONTACT INFO (Updated: Strict Left Alignment)
# ============================================================
st.write("")
st.write("")
st.write("")

# REMOVED columns logic to prevent centering issues.
# Added 'width: fit-content' to ensure it hugs the left side.

st.markdown("""
    <div style="
        border-left: 5px solid #006064; 
        background-color: transparent; 
        padding: 8px 12px; 
        font-family: Arial, sans-serif;
        width: fit-content; 
        max-width: 100%;
    ">
        <strong style="color: #006064; display: block; margin-bottom: 4px;">APP Support</strong>
        <div style="font-size: 15px; color: #333;">
            Xiaojing Sui: <a href="mailto:xiaojing.sui@northwestern.edu" style="color: #006064; text-weight: bold;">xiaojing.sui@northwestern.edu</a>
        </div>
    </div>
""", unsafe_allow_html=True)