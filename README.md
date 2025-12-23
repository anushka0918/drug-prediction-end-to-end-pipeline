# Drug Prediction End-to-End Pipeline

An end-to-end drug-target interaction / ligand-prediction pipeline combining retrieval, NLP, target extraction, model training/evaluation, and downstream validation. This repository contains data processing scripts, model wrappers (DeepPurpose integration), evaluation helpers, and example datasets.

---

## **Repository Structure**

```
main.py                    — Top-level orchestration for common workflows
ligand_prediction.py       — Scripts/functions for ligand/molecule prediction tasks
retrieval.py               — Retrieval of literature/abstracts and initial data collection
nlp_pipeline.py            — NLP preprocessing, entity extraction, and annotation flows
target_extraction.py       — Extract and post-process target lists from retrieved docs
validation.py              — Evaluation & scoring utilities
evaluate_davis.py          — Davis dataset evaluation helpers
enrichment_scoring.py      — Enrichment scoring utilities
utils.py                   — Shared helper functions
create_valid_subset.py     — Dataset helpers for DeepPurpose format
check_deeppurpose.py       — DeepPurpose compatibility checker
entities/                  — Curated entity extraction outputs
abstracts/                 — Retrieved literature abstracts
targets/                   — Extracted target lists
validated/                 — Final validated predictions
DeepPurpose/               — Third-party toolkit checkout (models/data)
requirements.txt           — Python dependencies
config.py                  — Configuration (paths, API keys)
 
```

---

## **Quick Start**

### 1. Create and activate virtual environment

```
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

### 2. Install dependencies

```
pip install -r requirements.txt
```

### 3. Configure environment

Edit `config.py` (paths, API keys, model locations) to match your setup.

### 4. Run pipeline

**Full pipeline:**
```
python main.py
```

**Individual stages:**
```
python retrieval.py
python nlp_pipeline.py
python target_extraction.py
python ligand_prediction.py
```

---

## **Data & Large Files**

Large artifacts generated in:
- `data/`
- `DeepPurpose/`
- `hf_model/`
- `result/`
- `save_folder/`
- `evaluation_results/`

**.gitignore** excludes these folders.

---

## **Handling Large Files & GitHub Push Failures**

### **Option A: Remove from Git index** (keeps files locally)

```
git rm --cached path/to/large_file
git commit -m "Remove large file from tracking"
```

### **Option B: Use Git LFS** (recommended for models)

```
git lfs install
git lfs track "*.bin" "*.pt" "*.h5" "*.pkl"
git add .gitattributes
git commit -m "Add Git LFS tracking"
git lfs migrate import --include="*.pt,*.bin"
```

### **Option C: Clean repository copy** (safest)

1. Copy project excluding `.venv/`, `DeepPurpose/`, `__pycache__/`
2. In clean folder:
```
git init
git branch -M main
git add .
git commit -m "Clean initial commit"
git remote add origin https://github.com/username/repo.git
git push -u origin main
```

---

## **Development Notes**

- **Models**: Ensure DeepPurpose/HF models available locally (never commit large files)
- **Dependencies**: Use `requirements.txt` or `DeepPurpose/environment.yml`
- **Config**: Customize `config.py` for your environment


---

## **Troubleshooting**

| Issue | Solution |
|-------|----------|
| Git rebase stuck | `git rebase --abort` |
| Git index errors | `git fsck && git gc` |
| Model not found | Check `config.py` paths |
| Push rejected (>100MB) | Use Git LFS or clean repo |

---

## **Contributing**

1. Fork repository
2. Create feature branch (`git checkout -b feature/AmazingFeature`)
3. Commit changes (`git commit -m 'Add some AmazingFeature'`)
4. Push branch (`git push origin feature/AmazingFeature`)
5. Open Pull Request

 
 
