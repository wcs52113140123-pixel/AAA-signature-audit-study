"""05_geneformer_isp.py — Geneformer V2-104M in-silico deletion in AAA smooth muscle cells.

Start state: AAA SMC (infrarenal; GSE166676 AAA, GSE237230, GSE224587). Goal state: non-aneurysmal ascending-aorta SMC (GSE155468 controls).
(GSE166676 control samples were excluded: their "SMC" cluster cells were largely epithelial contaminants.)
Each expressed gene is deleted in up to MAX_CELLS AAA SMC; the shift of the cell (CLS) embedding toward the
control-state embedding is recorded. Output: per-gene goal-state shift statistics (genes whose deletion moves
AAA SMC toward the control state are candidate disease-maintaining genes).
Run with: python scripts/05_geneformer_isp.py
"""
import os, sys, pickle
from geneformer import TranscriptomeTokenizer, EmbExtractor, InSilicoPerturber, InSilicoPerturberStats

B = os.path.abspath(os.environ.get("AAA_AUDIT_ROOT", "."))
MODEL = f"{B}/models/Geneformer/Geneformer-V2-104M"
IN_DIR = f"{B}/processed/scfm/h5ad_in"; TOK_DIR = f"{B}/processed/scfm/tokenized"
EMB_DIR = f"{B}/processed/scfm/state_embs"; ISP_DIR = f"{B}/processed/scfm/isp_raw"; STATS_DIR = f"{B}/processed/scfm/isp_stats"
for d in (IN_DIR, TOK_DIR, EMB_DIR, ISP_DIR, STATS_DIR): os.makedirs(d, exist_ok=True)
MAX_CELLS = int(os.environ.get("ISP_MAX_CELLS", "400")); BATCH = int(os.environ.get("ISP_BATCH", "64")); NPROC = 16

src = f"{B}/processed/scfm/smc_counts_for_geneformer.h5ad"
if not os.path.isfile(src): raise FileNotFoundError(src)
if not os.path.isdir(MODEL): raise FileNotFoundError(MODEL)
if min(MAX_CELLS, BATCH)<1: raise ValueError("Positive cell and batch limits required")
for folder in (IN_DIR,TOK_DIR,EMB_DIR,ISP_DIR,STATS_DIR):
    if os.listdir(folder): raise FileExistsError("Start in a fresh directory to avoid stale inputs: "+folder)
import hashlib,json
def sha256_file(path):
    digest=hashlib.sha256()
    with open(path,"rb") as handle:
        for block in iter(lambda:handle.read(2**20),b""): digest.update(block)
    return digest.hexdigest()
settings=dict(input_sha256=sha256_file(src),model="Geneformer-V2-104M",max_aaa_cells=MAX_CELLS,
              state_embedding_cap=2000,batch_size=BATCH,nproc=NPROC,
              model_files={os.path.relpath(os.path.join(d,n),MODEL):sha256_file(os.path.join(d,n))
                           for d,_,files in os.walk(MODEL) for n in sorted(files)})
with open(f"{B}/processed/scfm/run_settings.json","x") as cfg: json.dump(settings,cfg,indent=2)
os.symlink(src, f"{IN_DIR}/smc.h5ad")

# 1. tokenize (rank-value encoding, V2 dictionaries)
tok_file = f"{TOK_DIR}/smc.dataset"
if not os.path.exists(tok_file):
    tk = TranscriptomeTokenizer(custom_attr_name_dict={"state": "state", "region": "region", "dataset": "dataset"}, nproc=NPROC, model_version="V2")
    tk.tokenize_data(IN_DIR, TOK_DIR, "smc", file_format="h5ad")
print("tokenized ->", tok_file, flush=True)

states = {"state_key": "state", "start_state": "AAA", "goal_state": "Control", "alt_states": []}
flt = None   # GSE166676 "controls" were epithelium-contaminated and removed; goal state = ascending non-aneurysmal SMC (GSE155468); region confounding is a stated limitation

print("Configured maximum AAA cells",MAX_CELLS,flush=True)
if os.listdir(ISP_DIR) or os.listdir(STATS_DIR): raise FileExistsError("Use empty perturbation and statistics directories for each run")
# 2. state embeddings
emb_pkl = f"{EMB_DIR}/smc_state_embs.pkl"
if os.path.exists(emb_pkl):
    state_embs = pickle.load(open(emb_pkl, "rb"))
else:
    embex = EmbExtractor(model_type="Pretrained", num_classes=0, filter_data=flt, max_ncells=2000, emb_layer=-1,
                         summary_stat="exact_mean", forward_batch_size=BATCH, nproc=NPROC, model_version="V2")
    state_embs = embex.get_state_embs(states, MODEL, tok_file, EMB_DIR, "smc")
    pickle.dump(state_embs, open(emb_pkl, "wb"))
print("state embeddings:", list(state_embs.keys()), flush=True)

# 3. in-silico deletion of all expressed genes in AAA SMC
isp = InSilicoPerturber(perturb_type="delete", genes_to_perturb="all", combos=0, model_type="Pretrained", num_classes=0,
                        emb_mode="cls", filter_data=flt, cell_states_to_model=states, state_embs_dict=state_embs,
                        max_ncells=MAX_CELLS, emb_layer=-1, forward_batch_size=BATCH, nproc=NPROC, model_version="V2")
isp.perturb_data(MODEL, tok_file, ISP_DIR, "smc_delete")
print("perturbation done", flush=True)

# 4. goal-state shift statistics
st = InSilicoPerturberStats(mode="goal_state_shift", genes_perturbed="all", combos=0, cell_states_to_model=states, model_version="V2")
st.get_stats(ISP_DIR, None, STATS_DIR, "smc_delete_goal_shift")
print("stats written to", STATS_DIR, flush=True)
