"""Phase 3 notebooks (08_capstone) builder + glossary finalization helper.

Run: python build_phase3.py
"""

from __future__ import annotations

import json
from pathlib import Path

NB_DIR = Path(__file__).parent / "notebooks"
NB_DIR.mkdir(exist_ok=True)


def md(text: str) -> dict:
    return {"cell_type": "markdown", "metadata": {}, "source": text.splitlines(keepends=True)}


def code(text: str) -> dict:
    return {
        "cell_type": "code",
        "metadata": {},
        "execution_count": None,
        "outputs": [],
        "source": text.splitlines(keepends=True),
    }


def write_notebook(name: str, cells: list[dict]) -> None:
    nb = {
        "cells": cells,
        "metadata": {
            "kernelspec": {"display_name": "Python (sc-tutorial)", "language": "python", "name": "sc-tutorial"},
            "language_info": {"name": "python", "version": "3.11"},
        },
        "nbformat": 4,
        "nbformat_minor": 5,
    }
    path = NB_DIR / name
    with open(path, "w", encoding="utf-8") as f:
        json.dump(nb, f, ensure_ascii=False, indent=1)
    print(f"wrote {path}")


# ===========================================================================
# 08_capstone.ipynb
# ===========================================================================

capstone_cells = [
    md(
        """# 08. Capstone — 새 데이터셋에 파이프라인 적용하기

**이 노트북의 목적**
1장~7장에서 배운 파이프라인(QC → 정규화 → PCA → batch → 클러스터링 → annotation)을 처음 보는 데이터셋에 혼자 적용해봅니다. 본문은 **스켈레톤**(빈칸 + 안내)만 제공하고, 정답은 노트북 끝의 펴짐셀에 있습니다.

> **🎯 학습 목표**: "scanpy 함수를 외운 게 아니라 파이프라인의 의미를 이해했는가"의 자체 검증.

---

## 데이터셋: 10x PBMC 5k (Next GEM chemistry, aggregated)

지금까지 쓰던 도너 3명(1k_v3 + 1k_v2 + 5k_v3)과는 다른 chemistry(Next GEM)의 PBMC 데이터입니다. ~5,000 세포. batch 변수가 없으므로 4장(Harmony/scVI)은 생략하고 나머지 단계만 적용합니다.

**다운로드 URL**: `https://cf.10xgenomics.com/samples/cell-exp/3.1.0/5k_pbmc_NGSC3_aggr/5k_pbmc_NGSC3_aggr_filtered_feature_bc_matrix.h5`

## 채점 체크리스트

다음 항목들이 모두 ✅로 끝나면 합격입니다. 각 단계의 자가검증 셀이 통과해야 합니다.

- [ ] **C1. 데이터 로드** — `.h5` 다운로드, `sc.read_10x_h5`로 AnnData 생성 → `adata.n_obs > 5000`
- [ ] **C2. QC** — `pct_counts_mt` 계산, MAD 기반 outlier + 미토 컷오프, doublet 제거 → 필터링 후 `n_obs` 출력
- [ ] **C3. 정규화** — counts 백업, `normalize_total` + `log1p`, HVG 2000 선택 → `var['highly_variable'].sum() == 2000`
- [ ] **C4. 차원축소** — scale, PCA(30), neighbors, UMAP → `obsm`에 `X_pca`, `X_umap` 존재
- [ ] **C5. 클러스터링** — Leiden(resolution=0.5) → `obs['leiden'].nunique() >= 6`
- [ ] **C6. Marker DE** — Wilcoxon으로 클러스터별 top-5 marker 추출 → 표 출력
- [ ] **C7. 수동 annotation** — `PBMC_MARKERS` 사전 사용해 클러스터 라벨 부여 → `obs['cell_type']` 채움
- [ ] **C8. CellTypist 비교** — 자동 라벨링 후 confusion matrix 출력
- [ ] **C9. 보고** — 마지막 셀에서 한 단락으로 "이 데이터셋의 주요 세포 구성"을 적기

---
"""
    ),
    md(
        """## 환경 + 경로
"""
    ),
    code(
        """from pathlib import Path
import urllib.request
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scanpy as sc
import anndata as ad

np.random.seed(0)
sc.settings.verbosity = 1
sc.settings.set_figure_params(dpi=80, frameon=False, figsize=(4, 4), facecolor="white")

ROOT = Path("..")
RAW = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
RAW.mkdir(parents=True, exist_ok=True)
PROCESSED.mkdir(parents=True, exist_ok=True)

# 10x Genomics 서버는 Python 기본 User-Agent를 막으므로 브라우저 흉내
opener = urllib.request.build_opener()
opener.addheaders = [("User-Agent", "Mozilla/5.0")]
urllib.request.install_opener(opener)

# 5k PBMC NGSC3(Next GEM Single Cell 3') — 1~6장에서 쓰지 않은 chemistry
CAPSTONE_URL = "https://cf.10xgenomics.com/samples/cell-exp/3.1.0/5k_pbmc_NGSC3_aggr/5k_pbmc_NGSC3_aggr_filtered_feature_bc_matrix.h5"
CAPSTONE_PATH = RAW / "capstone_pbmc5k.h5"
"""
    ),
    md(
        """## C1. 데이터 로드 (직접 작성)

다음을 채우세요:
1. `CAPSTONE_PATH`가 없으면 `urllib.request.urlretrieve`로 다운로드
2. `sc.read_10x_h5(CAPSTONE_PATH)`로 읽고 `var_names_make_unique()`
3. `print(adata)`
"""
    ),
    code(
        """# TODO: 직접 작성
adata = ...
"""
    ),
    md(
        """**자가검증 C1**:
"""
    ),
    code(
        """assert isinstance(adata, ad.AnnData), "adata가 AnnData가 아닙니다"
assert adata.n_obs > 5000, f"세포 수가 너무 적음: {adata.n_obs}"
print(f"✅ C1 통과: n_obs={adata.n_obs}, n_vars={adata.n_vars}")
"""
    ),
    md(
        """## C2. QC (직접 작성)

다음을 수행:
1. 미토 유전자(`MT-` 시작) 표시
2. `sc.pp.calculate_qc_metrics`
3. log space에서 MAD 기반 outlier (5 MAD) + `pct_counts_mt > 10` 조건
4. `sc.pp.scrublet`으로 doublet 탐지
5. outlier·doublet 제거
6. `sc.pp.filter_genes(min_cells=3)`
"""
    ),
    code(
        """# TODO: 직접 작성
"""
    ),
    md("""**자가검증 C2**: 필터링 후 `adata.n_obs`를 출력하고, QC 전후 차이를 한 줄로 보고하세요.
"""),
    md(
        """## C3. 정규화 + HVG (직접 작성)

1. `adata.layers["counts"] = adata.X.copy()`
2. `sc.pp.normalize_total(target_sum=1e4)`
3. `sc.pp.log1p`
4. `sc.pp.highly_variable_genes(n_top_genes=2000, flavor='seurat_v3', layer='counts')` — 이 데이터는 단일 샘플이므로 `batch_key` 불필요
"""
    ),
    code(
        """# TODO: 직접 작성
"""
    ),
    code(
        """assert int(adata.var['highly_variable'].sum()) == 2000
print(f"✅ C3 통과: HVG=2000")
"""
    ),
    md(
        """## C4. PCA + UMAP (직접 작성)

`sc.pp.scale` → `sc.tl.pca(n_comps=30)` → `sc.pp.neighbors(n_pcs=30)` → `sc.tl.umap`
"""
    ),
    code(
        """# TODO: 직접 작성
"""
    ),
    code(
        """assert "X_pca" in adata.obsm
assert "X_umap" in adata.obsm
print(f"✅ C4 통과: obsm keys = {list(adata.obsm.keys())}")
sc.pl.umap(adata, color="pct_counts_mt")
"""
    ),
    md(
        """## C5. Leiden (직접 작성)

`sc.tl.leiden(resolution=0.5, random_state=0)` → UMAP에 색칠
"""
    ),
    code(
        """# TODO: 직접 작성
"""
    ),
    code(
        """n_clusters = adata.obs['leiden'].nunique()
assert n_clusters >= 6, f"클러스터 수가 너무 적음: {n_clusters}"
print(f"✅ C5 통과: n_clusters={n_clusters}")
"""
    ),
    md(
        """## C6. Marker Gene DE (직접 작성)

`sc.tl.rank_genes_groups(method='wilcoxon')` → 클러스터별 top-5 marker 표 출력
"""
    ),
    code(
        """# TODO: 직접 작성
markers_df = ...
print(markers_df)
"""
    ),
    md(
        """## C7. 수동 Annotation (직접 작성)

6장의 `PBMC_MARKERS` 사전을 그대로 사용해 클러스터에 라벨 부여.
"""
    ),
    code(
        """PBMC_MARKERS = {
    "T cell (CD4)":   ["CD3D", "CD3E", "CD4", "IL7R"],
    "T cell (CD8)":   ["CD3D", "CD8A", "CD8B"],
    "NK cell":        ["GNLY", "NKG7", "KLRD1"],
    "B cell":         ["CD19", "MS4A1", "CD79A"],
    "Monocyte (CD14)":["CD14", "LYZ", "S100A8"],
    "Monocyte (FCGR3A)": ["FCGR3A", "MS4A7"],
    "Dendritic cell": ["FCER1A", "CST3"],
    "Platelet":       ["PPBP", "PF4"],
}

# TODO: 6장 패턴대로 score_genes → 클러스터별 평균 → idxmax → 라벨 매핑
"""
    ),
    code(
        """sc.pl.umap(adata, color="cell_type", legend_loc="on data")
print(adata.obs["cell_type"].value_counts())
"""
    ),
    md(
        """## C8. CellTypist 비교 (직접 작성)
"""
    ),
    code(
        """# TODO: 6장 패턴 그대로
import celltypist
from celltypist import models
"""
    ),
    code(
        """confusion = pd.crosstab(adata.obs["cell_type"], adata.obs["majority_voting"])
print(confusion)
"""
    ),
    md(
        """## C9. 보고

아래 마크다운 셀에 한 단락(3–5 문장)으로 다음을 적으세요:
- 이 데이터셋의 주요 세포 구성 (대략 비율)
- 가장 비중이 큰 세포타입
- 수동 라벨과 CellTypist가 크게 다른 클러스터가 있다면 어디인지, 왜 그럴지
- 1~7장 PBMC 결과와 비교해 비슷한 점·다른 점

(이 셀을 마크다운으로 바꿔서 작성)
"""
    ),
    md(
        """---

## 정답 노트북

직접 푼 다음에만 아래 펴짐셀을 여세요.

<details>
<summary>📖 전체 정답 보기</summary>

각 셀의 정답 코드 예시:

**C1**
```python
if not CAPSTONE_PATH.exists():
    urllib.request.urlretrieve(CAPSTONE_URL, CAPSTONE_PATH)
adata = sc.read_10x_h5(CAPSTONE_PATH)
adata.var_names_make_unique()
print(adata)
```

**C2**
```python
from scipy.stats import median_abs_deviation
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

def is_outlier(values, n_mads=5.0):
    med = np.median(values); mad = median_abs_deviation(values, scale="normal")
    return (values < med - n_mads * mad) | (values > med + n_mads * mad)

log_counts = np.log1p(adata.obs["total_counts"].to_numpy())
log_genes = np.log1p(adata.obs["n_genes_by_counts"].to_numpy())
adata.obs["outlier"] = is_outlier(log_counts) | is_outlier(log_genes) | (adata.obs["pct_counts_mt"] > 10)
sc.pp.scrublet(adata, random_state=0)
adata = adata[~adata.obs["outlier"] & ~adata.obs["predicted_doublet"]].copy()
sc.pp.filter_genes(adata, min_cells=3)
```

**C3**
```python
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="seurat_v3", layer="counts")
adata.layers["log1p"] = adata.X.copy()    # 6장 CellTypist용 백업
```

**C4**
```python
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=30, random_state=0)
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30, random_state=0)
sc.tl.umap(adata, random_state=0)
```

**C5**
```python
sc.tl.leiden(adata, resolution=0.5, random_state=0)
sc.pl.umap(adata, color="leiden", legend_loc="on data")
```

**C6**
```python
sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", use_raw=False)
result = adata.uns['rank_genes_groups']
markers_df = pd.DataFrame({g: result['names'][g][:5] for g in result['names'].dtype.names})
```

**C7**
```python
for ct, ms in PBMC_MARKERS.items():
    present = [g for g in ms if g in adata.var_names]
    sc.tl.score_genes(adata, gene_list=present, score_name=f"score_{ct}", random_state=0)
score_cols = [c for c in adata.obs.columns if c.startswith("score_")]
mean_score = adata.obs.groupby("leiden", observed=True)[score_cols].mean()
mean_score.columns = [c.replace("score_", "") for c in mean_score.columns]
cluster_to_label = mean_score.idxmax(axis=1).to_dict()
adata.obs["cell_type"] = adata.obs["leiden"].map(cluster_to_label).astype("category")
```

**C8**
```python
models.download_models(model="Immune_All_Low.pkl")
adata_ct = adata.copy()
adata_ct.X = adata_ct.layers["log1p"].copy()    # CellTypist는 log1p .X를 요구
predictions = celltypist.annotate(adata_ct, model="Immune_All_Low.pkl",
                                   majority_voting=True, over_clustering="leiden")
adata.obs["majority_voting"] = predictions.predicted_labels["majority_voting"].astype("category").values
```

</details>

---

## 저장
"""
    ),
    code(
        """out = PROCESSED / "08_capstone.h5ad"
adata.write_h5ad(out)
print(f"\\n저장: {out}")
print("\\n축하합니다 — capstone 완료 🎉")
"""
    ),
    md(
        """## 다음 단계

이 자료를 다 마쳤다면 추가로 권장하는 학습 경로:

- **[single-cell best practices](https://www.sc-best-practices.org/)** — 더 깊은 통계·방법론 다룸
- **scanpy 공식 튜토리얼** — 새 기능 따라잡기
- **scvi-tools 튜토리얼** — VAE 계열 더 깊이
- **scverse 생태계** — squidpy(spatial), muon(multi-modal), scvelo(RNA velocity)
- **CellxGene Discover** — 공개된 수많은 single-cell 데이터셋 탐색

좋은 분석 되세요.
"""
    ),
]

write_notebook("08_capstone.ipynb", capstone_cells)

print("\nPhase 3 노트북 작성 완료.")
