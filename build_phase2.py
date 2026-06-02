"""Phase 2 notebooks (02-07) builder.

Run: python build_phase2.py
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


# Common preamble cell shared by chapters 02–07
COMMON_PREAMBLE = """from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scanpy as sc
import anndata as ad

np.random.seed(0)
sc.settings.verbosity = 1
sc.settings.set_figure_params(dpi=80, frameon=False, figsize=(4, 4), facecolor="white")

ROOT = Path("..")
PROCESSED = ROOT / "data" / "processed"
"""


# ===========================================================================
# 02_norm_hvg.ipynb
# ===========================================================================

norm_cells = [
    md(
        """# 02. 정규화와 Highly Variable Gene 선택

**이 노트북에서 하는 일**
1. 1장에서 저장한 `01_qc.h5ad` 로드
2. raw counts를 `adata.layers['counts']`에 보존
3. size factor 기반 정규화 → log1p 변환
4. 평균-분산 관계 회귀로 highly variable gene(HVG) 선택
5. `02_norm.h5ad` 저장 + 자가검증

**예상 시간**: 60분

**통계 키워드**: 분산 안정화 변환(variance stabilizing transform), 평균-분산 관계, residual-based feature selection
"""
    ),
    md(
        """## 1. 환경과 데이터 로드
"""
    ),
    code(COMMON_PREAMBLE + """\nadata = sc.read_h5ad(PROCESSED / "01_qc.h5ad")\nprint(adata)\n"""),
    md(
        """## 2. 왜 정규화가 필요한가 — 통계학적 관점

각 세포의 **total UMI 수**(library size)는 세포 크기, 포획 효율, 시퀀싱 깊이에 따라 다릅니다. 두 세포가 같은 발현 패턴을 가져도 한 쪽은 5,000 UMI, 다른 쪽은 50,000 UMI일 수 있습니다.

> 이건 통계학에서 자주 보는 **상대빈도 vs 절대빈도** 문제입니다. 비교 가능하게 만들려면 어떤 분모로 나눠야 합니다.

scanpy 표준 절차:
1. 각 세포 카운트를 **median total count**로 스케일 (size factor 정규화)
2. $\\log(1 + x)$ 변환 (log1p)

수식으로:
$$\\tilde{x}_{ij} = \\log\\left(1 + \\frac{x_{ij}}{s_i} \\cdot t\\right), \\quad s_i = \\sum_j x_{ij},\\ t = \\text{median}_i\\, s_i$$

여기서 $s_i$는 세포 $i$의 size factor, $t$는 타깃 스케일(보통 median 또는 1e4).

> **🧬 통계학 메모: 왜 log1p인가** — count 데이터는 Poisson/NB에 가깝습니다. NB 분포에서 $\\mathrm{Var}(X) = \\mu + \\alpha\\mu^2$ (μ에 강하게 의존). $\\log$ 변환은 평균이 큰 곳에서 분산을 압축해 분산 안정화 효과를 줍니다. `+1`은 $\\log 0$ 회피.
"""
    ),
    md(
        """## 3. raw counts 보존 + 정규화 + log1p

미래의 batch correction(특히 scVI)이나 marker DE는 raw count가 필요할 수 있어 `layers['counts']`에 백업해둡니다.
"""
    ),
    code(
        """# raw count 백업
adata.layers["counts"] = adata.X.copy()

# size factor 정규화 (target_sum=1e4가 scanpy 관례)
sc.pp.normalize_total(adata, target_sum=1e4)

# log1p
sc.pp.log1p(adata)

# 정규화/log 후 결과는 adata.X에. raw는 adata.layers['counts']에 유지.
print("X (log-normalized) head:")
print(adata.X[:3, :3].toarray())
print("\\nlayers['counts'] head:")
print(adata.layers['counts'][:3, :3].toarray())
"""
    ),
    md(
        """> **💡 해보기**: `adata.X[:, 0].toarray()`의 mean·var를 계산하고, 같은 유전자의 `layers['counts']`에서 mean·var와 비교하세요. log1p 후 분산이 평균에 비해 어떻게 변했나요?
"""
    ),
    md(
        """## 4. Highly Variable Gene 선택

20,000개 유전자 중 대부분은 모든 세포에서 비슷한 발현(housekeeping) 또는 모두 0. PCA·클러스터링에 도움 안 됩니다. **세포 간 분산이 큰 유전자**만 골라 시그널-노이즈 비를 높입니다.

scanpy `sc.pp.highly_variable_genes` (flavor='seurat_v3' 또는 'cell_ranger')의 핵심 아이디어:
1. 평균 발현을 x축, 분산을 y축에 놓고 회귀선을 그림(보통 LOESS)
2. 회귀선 대비 **residual(잔차)이 큰 유전자**가 HVG
3. 상위 N개(보통 2000~3000)를 선택

> **🧬 통계학 메모**: 평균-분산 회귀는 NB 분포 가정 하 mean-variance trend를 모델링하는 것과 같습니다. residual variance가 큰 유전자는 "기대보다 더 많이 변동하는" 유전자 — 생물학적 시그널 후보.

이 튜토리얼은 `flavor='seurat_v3'`를 씁니다 — raw counts에서 직접 계산 (그래서 `layers='counts'` 지정).
"""
    ),
    code(
        """sc.pp.highly_variable_genes(
    adata,
    n_top_genes=2000,
    flavor="seurat_v3",
    layer="counts",          # raw counts 사용
    batch_key="donor",       # 도너별로 분산 계산 후 합산 — batch 편향 줄임
)
print(f"HVG 수: {int(adata.var['highly_variable'].sum())}")
print(adata.var[['highly_variable', 'highly_variable_rank', 'means', 'variances']].head())

# log1p normalized 값을 layer에도 백업해둡니다.
# 3장의 sc.pp.scale이 .X를 z-score로 덮어쓰므로, CellTypist(6장) 같이
# log1p 입력을 요구하는 도구에서 이 layer를 다시 .X로 복원해야 합니다.
adata.layers["log1p"] = adata.X.copy()
"""
    ),
    code(
        """sc.pl.highly_variable_genes(adata)
"""
    ),
    md(
        """위 그림에서 빨간 점이 HVG, 회색 점이 non-HVG. x축은 평균 발현, y축은 분산. 빨간 점들이 회귀선 위쪽으로 떠있음을 확인하세요.

> **💡 해보기**: `n_top_genes`를 500 → 5000으로 바꾸면 회색·빨간 비율이 어떻게 변하나요?
"""
    ),
    md(
        """## 5. 저장 + 자가검증
"""
    ),
    code(
        """# === 자가검증 ===
print(f"adata.n_obs                       = {adata.n_obs}")
print(f"adata.n_vars                      = {adata.n_vars}")
print(f"sum(highly_variable)              = {int(adata.var['highly_variable'].sum())}")
print(f"mean log1p(X) (전체)              = {float(adata.X.mean()):.4f}")
print(f"mean counts (보존된 raw)          = {float(adata.layers['counts'].mean()):.4f}")

out = PROCESSED / "02_norm.h5ad"
adata.write_h5ad(out)
print(f"\\n저장: {out}")
"""
    ),
    md(
        """## 연습문제

1. 정규화 전에 `layers['counts']`로 raw를 백업해두는 이유 두 가지를 적으세요. (힌트: scVI, marker DE)
2. `target_sum=1e4` 대신 `1e6`을 쓰면 log1p 후 값의 스케일이 어떻게 달라집니까? 결과의 *상대적인* 의미는 같습니까?
3. HVG 선택에서 `batch_key='donor'`를 빼면 어떤 편향이 생길 수 있나요?

<details>
<summary>해답 보기</summary>

1. (a) scVI는 NB likelihood를 raw count에서 직접 모델링하므로 raw가 필요. (b) marker DE의 Wilcoxon은 log값에도 잘 동작하지만, t-test·logistic regression flavor나 일부 DE 도구는 raw를 요구.
2. 상수배 차이 → log 후 상수 덧셈 차이. PCA·클러스터링·DE의 *상대적인* 결과는 동일 (PCA는 평균 제거, DE는 차이만 봄). 절대값을 다른 분석과 비교할 때만 주의.
3. 한 도너에 특이한 발현 패턴(예: 그 도너만 가진 클론, 특정 감염)이 "세포 간 분산이 큰 유전자"로 잡혀 HVG에 들어감 → 이후 PCA가 도너 차이를 따라가 batch effect 확대.

</details>
"""
    ),
    md(
        """---
다음: `03_pca_neighbors.ipynb`
"""
    ),
]

write_notebook("02_norm_hvg.ipynb", norm_cells)


# ===========================================================================
# 03_pca_neighbors.ipynb
# ===========================================================================

pca_cells = [
    md(
        """# 03. PCA, Neighbor Graph, UMAP

**이 노트북에서 하는 일**
1. 2장 결과 로드
2. HVG만 골라 standardize → PCA
3. PC 수 결정(scree plot / variance ratio)
4. PCA 공간에서 k-NN neighbor graph
5. UMAP 임베딩 + 시각화
6. `03_pca.h5ad` 저장

**예상 시간**: 60분

**통계 키워드**: PCA = centered SVD, scree plot, k-NN graph, manifold learning, cross-entropy
"""
    ),
    md(
        """## 1. 로드
"""
    ),
    code(COMMON_PREAMBLE + """\nadata = sc.read_h5ad(PROCESSED / "02_norm.h5ad")\nprint(adata)\n"""),
    md(
        """## 2. PCA

scanpy의 `sc.tl.pca`는 다음을 합니다.
1. HVG만 사용 (`use_highly_variable=True`)
2. 평균 0 centering (z-score는 옵션)
3. SVD (보통 ARPACK, 50차원 기본)

> **🧬 통계학 메모**: scRNA-seq에서 흔히 "scale 후 PCA"를 권장하는데, 이건 z-score 표준화 — 분산이 큰 소수 유전자가 PCA를 지배하는 걸 막기 위함. scanpy 1.10 기본은 zero_center=True지만 sparse를 깨지 않도록 항등 평균만 빼는 트릭. raw에서 직접 PCA를 하면 mean과 dispersion이 큰 유전자가 PC1·PC2를 차지.
"""
    ),
    code(
        """sc.pp.scale(adata, max_value=10)   # z-score, 극단값 클리핑
sc.tl.pca(adata, n_comps=50, random_state=0)
print(adata.obsm['X_pca'].shape)
print(adata.varm['PCs'].shape)
"""
    ),
    md(
        """### 몇 개의 PC를 쓸 것인가 — scree plot
"""
    ),
    code(
        """sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True)
"""
    ),
    md(
        """변동량이 급격히 꺾이는 구간(elbow) 직전까지가 의미 있는 PC. scRNA-seq에서는 보통 20~50을 씁니다. 이 자료는 30으로 고정.

> **💡 해보기**: 위 그림을 보고 elbow가 어디인지 추정해보세요. 통계학적으로 elbow가 의미 있는 cutoff인지에 대해서는 논쟁이 많습니다 (Horn's parallel analysis 등 더 엄밀한 기준이 있음).
"""
    ),
    code(
        """N_PCS = 30
sc.pl.pca(adata, color="donor", components=["1,2", "3,4"])
"""
    ),
    md(
        """위 그림에서 도너별로 클러스터가 살짝 갈라져 있나요? 그게 batch effect입니다 — 4장에서 보정합니다.
"""
    ),
    md(
        """## 3. Neighbor graph

UMAP·Leiden은 모두 그래프 위에서 동작합니다. PCA 공간의 각 세포에 대해 **k-nearest neighbor**를 찾아 sparse 그래프를 만듭니다.
"""
    ),
    code(
        """sc.pp.neighbors(adata, n_neighbors=15, n_pcs=N_PCS, random_state=0)
print(adata.obsp['connectivities'].shape)   # sparse 인접 행렬
print(f"평균 이웃 수: {adata.obsp['connectivities'].getnnz(axis=1).mean():.2f}")
"""
    ),
    md(
        """> **🧬 통계학 메모**: `n_neighbors=15`는 robust한 기본값. 작을수록 local 구조 강조 (세부 클러스터), 클수록 global 구조 강조 (큰 덩어리). 이건 KDE의 bandwidth와 같은 bias-variance trade-off입니다.
"""
    ),
    md(
        """## 4. UMAP

UMAP은 위 그래프를 저차원(보통 2D)에 임베딩합니다. 손실함수는 두 분포 사이의 cross-entropy:
- 고차원 그래프의 edge weight를 "이 두 세포가 이웃일 확률"로 해석
- 저차원에 같은 두 점이 이웃일 확률을 매칭

자세한 유도는 생략 — "$t$-SNE의 사촌이고, global 구조 더 잘 살린다" 정도면 충분.
"""
    ),
    code(
        """sc.tl.umap(adata, random_state=0)
sc.pl.umap(adata, color=["donor", "n_genes_by_counts", "pct_counts_mt"])
"""
    ),
    md(
        """첫 그림에서 도너끼리 색이 다르게 섞여 있는지, 아니면 도너별 영역이 분리되는지 보세요. 분리되어 있다면 4장 batch correction이 필요한 신호입니다.
"""
    ),
    md(
        """## 5. 저장 + 자가검증
"""
    ),
    code(
        """print(f"adata.n_obs                = {adata.n_obs}")
print(f"adata.obsm['X_pca'].shape   = {adata.obsm['X_pca'].shape}")
print(f"adata.obsm['X_umap'].shape  = {adata.obsm['X_umap'].shape}")
print(f"variance ratio[:3]          = {adata.uns['pca']['variance_ratio'][:3].round(4)}")
print(f"mean |UMAP|                 = {float(np.abs(adata.obsm['X_umap']).mean()):.4f}")

out = PROCESSED / "03_pca.h5ad"
adata.write_h5ad(out)
print(f"\\n저장: {out}")
"""
    ),
    md(
        """## 연습문제

1. PCA 전에 `sc.pp.scale`(z-score)을 하지 않으면 어떤 일이 일어나나요? 가장 분산이 큰 유전자(예: 미토 유전자)가 PC1을 지배하는 사례를 만들어 보일 수 있습니까?
2. `n_neighbors`를 5와 50으로 바꾸어 UMAP을 다시 그렸을 때, 시각적으로 어떤 차이가 예상됩니까? 통계학적 trade-off로 설명하세요.
3. UMAP에서 두 클러스터 사이의 거리에 생물학적 의미를 부여해도 됩니까? 왜 안 되는지 cross-entropy 손실의 특성으로 설명해보세요.

<details>
<summary>해답 보기</summary>

1. 분산 큰 유전자가 PC1을 잡아먹어 다른 시그널이 묻힙니다. 미토 비율이 안 잘린 데이터에서 자주 발생. `sc.pp.scale` 후에도 `max_value=10`으로 극단값 cap.
2. n=5: local 구조 과적합, 잡음 노출. n=50: 큰 덩어리만 보임, 미세 구조 손실. KDE bandwidth와 같은 bias-variance.
3. UMAP의 cross-entropy는 *가까운 쌍*은 가깝게, *먼 쌍*은 멀게라는 ordinal 제약만 줍니다. 실제 거리값의 크기는 보존하지 않으므로 "A-B 거리가 A-C의 2배"라고 말할 수 없습니다. PCA 거리·diffusion distance는 다름.

</details>
"""
    ),
    md("""---\n다음: `04_batch.ipynb`\n"""),
]

write_notebook("03_pca_neighbors.ipynb", pca_cells)


# ===========================================================================
# 04_batch.ipynb
# ===========================================================================

batch_cells = [
    md(
        """# 04. Batch Correction — Harmony와 scVI

**이 노트북에서 하는 일**
1. 3장 결과 로드, batch effect 시각 확인
2. **Harmony** (harmonypy) — iterative clustering + ridge 회귀, CPU로 빠름
3. **scVI** (scvi-tools) — Negative Binomial likelihood + VAE, GPU 권장
4. 두 결과를 UMAP에 나란히 그려 비교
5. `04_batch.h5ad` 저장

**예상 시간**: 90분 (scVI 학습 ~10–30분)

**⚠ scVI 섹션 안내**:
- 로컬 CPU: max_epochs=50, ~20분 (이 노트북 기본)
- 로컬 GPU: max_epochs=400, ~3분 (실전 권장)
- **Colab GPU 권장**: 노트북 상단의 `[Colab에서 열기]` 사용

**통계 키워드**: iterative reweighting, ridge regression, EM-style alternation, NB likelihood, VAE, ELBO
"""
    ),
    md(
        """## 1. 로드 및 batch 시각 확인
"""
    ),
    code(COMMON_PREAMBLE + """\nadata = sc.read_h5ad(PROCESSED / "03_pca.h5ad")\nsc.pl.umap(adata, color="donor", title="Before batch correction")\n"""),
    md(
        """## 2. Harmony — "익숙한 그거"로 풀어쓰기

Harmony 알고리즘 (Korsunsky et al. 2019)을 한 줄로 요약:

> PCA 공간에서 (1) **소프트 클러스터링**으로 세포를 그룹화 → (2) 각 클러스터 내에서 batch 변수에 대한 **ridge 회귀**로 batch 효과를 빼냄 → (1)로 되돌아가 반복.

통계학과 익숙한 표현으로:
- (1) = mixture model의 E-step (각 세포의 클러스터 책임도)
- (2) = penalized regression의 closed-form
- 전체 = EM 알고리즘의 일반화

수식 (개략):
$$\\hat{Z}^{(t+1)} = Z - \\sum_k R_k \\cdot \\beta_k^{(t)}$$
여기서 $Z$는 PCA embedding, $R_k$는 클러스터 $k$ 책임도, $\\beta_k^{(t)}$는 클러스터 $k$의 batch 효과 추정량.
"""
    ),
    code(
        """import scanpy.external as sce
sce.pp.harmony_integrate(adata, key="donor", basis="X_pca", adjusted_basis="X_pca_harmony", random_state=0)
print(adata.obsm['X_pca_harmony'].shape)
"""
    ),
    code(
        """# Harmony 결과로 다시 neighbor graph + UMAP
sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=15, random_state=0, key_added="harmony")
sc.tl.umap(adata, neighbors_key="harmony", random_state=0)
adata.obsm["X_umap_harmony"] = adata.obsm["X_umap"].copy()

sc.pl.embedding(adata, basis="X_umap_harmony", color="donor", title="After Harmony")
"""
    ),
    md(
        """## 3. scVI — VAE로 latent batch-free representation

scVI (Lopez et al. 2018)는 다음 생성 모델을 가정합니다:
- 잠재변수 $z_n \\sim \\mathcal{N}(0, I)$
- 디코더로 $\\rho_n = f_\\theta(z_n, s_n)$ ($s_n$은 batch 공변량)
- 카운트 $x_{ng} \\sim \\text{NB}(\\mu = l_n \\rho_{ng}, \\theta_g)$

학습은 ELBO 최대화:
$$\\log p(x) \\geq \\mathbb{E}_{q(z|x)}[\\log p(x|z)] - \\mathrm{KL}(q(z|x) \\| p(z))$$

**핵심**: $z$는 batch 정보 없이 학습되도록 인코더에 batch를 입력하지 않고, 디코더만 batch를 받음 → $z$는 batch-free latent.

> **🛠 실행 옵션**: 아래 셀은 max_epochs를 환경에 맞게 자동 조정합니다. GPU 감지 시 큰 값, CPU면 작은 값.
"""
    ),
    code(
        """import scvi
import torch

USE_GPU = torch.cuda.is_available()
MAX_EPOCHS = 400 if USE_GPU else 50

print(f"GPU 감지: {USE_GPU}, max_epochs={MAX_EPOCHS}")

# scVI는 raw count layer를 요구
scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key="donor")
model = scvi.model.SCVI(adata, n_latent=30, n_layers=2)
model.train(max_epochs=MAX_EPOCHS, check_val_every_n_epoch=10, accelerator="auto")
"""
    ),
    code(
        """adata.obsm["X_scVI"] = model.get_latent_representation()
print(adata.obsm["X_scVI"].shape)
"""
    ),
    code(
        """# scVI 결과로 다시 neighbor graph + UMAP
sc.pp.neighbors(adata, use_rep="X_scVI", n_neighbors=15, random_state=0, key_added="scvi")
sc.tl.umap(adata, neighbors_key="scvi", random_state=0)
adata.obsm["X_umap_scvi"] = adata.obsm["X_umap"].copy()

sc.pl.embedding(adata, basis="X_umap_scvi", color="donor", title="After scVI")
"""
    ),
    md(
        """## 4. 세 임베딩 비교
"""
    ),
    code(
        """fig, axes = plt.subplots(1, 3, figsize=(15, 4))
sc.pl.embedding(adata, basis="X_umap", color="donor", ax=axes[0], show=False, title="Before")
sc.pl.embedding(adata, basis="X_umap_harmony", color="donor", ax=axes[1], show=False, title="Harmony")
sc.pl.embedding(adata, basis="X_umap_scvi", color="donor", ax=axes[2], show=False, title="scVI")
plt.tight_layout()
plt.show()
"""
    ),
    md(
        """### 어느 게 더 나은가

**정량적으로 비교하려면**: LISI score (도너 다양성), kBET (batch acceptance), ARI (보존된 세포타입 구조) 같은 메트릭을 씁니다. 이 튜토리얼은 시각 비교에서 멈춥니다.

**일반적인 경향**:
- Harmony: 빠르고 보통 충분. PCA 공간 위의 선형 보정이라 큰 효과는 잘 못 잡음.
- scVI: 더 강한 보정. 비선형 디코더 + 확률 모델 → batch가 강한 데이터에 강건. 단 학습 시간 + 하이퍼파라미터 민감.

> **💡 해보기**: 두 UMAP에서 도너 색이 얼마나 잘 섞였는지 눈으로 비교하세요. 너무 섞이면(어떤 클러스터든 세 도너가 1:1:1) 진짜 batch 차이 + 생물학적 차이도 같이 지운 것일 수 있어 over-correction 의심.
"""
    ),
    md(
        """## 5. 저장
"""
    ),
    code(
        """# 어느 임베딩을 다음 장 기본으로 쓸지 결정 — 이 자료는 Harmony를 메인으로
adata.obsm["X_main"] = adata.obsm["X_pca_harmony"].copy()
sc.pp.neighbors(adata, use_rep="X_main", n_neighbors=15, random_state=0)
sc.tl.umap(adata, random_state=0)

print(f"obsm 키: {list(adata.obsm.keys())}")
print(f"adata.n_obs = {adata.n_obs}")
print(f"mean |X_pca_harmony| = {float(np.abs(adata.obsm['X_pca_harmony']).mean()):.4f}")
print(f"mean |X_scVI|        = {float(np.abs(adata.obsm['X_scVI']).mean()):.4f}")

out = PROCESSED / "04_batch.h5ad"
adata.write_h5ad(out)
print(f"\\n저장: {out}")
"""
    ),
    md(
        """## 6. 왜 두 결과가 다른가 (재현성 박스)

- Harmony: random_state 고정 + 같은 입력 = 결정적
- scVI: random_state + epoch 수 + GPU/CPU 부동소수점 비결정성 때문에 마이크로 다름. epoch 충분히 늘리면 좌표 회전 정도의 차이만 남음.

따라서 scVI의 절대 좌표보다 **클러스터 구조** 또는 **이웃 그래프**를 다음 단계로 넘기는 게 안전합니다.
"""
    ),
    md(
        """## 연습문제

1. Harmony를 EM의 변형으로 해석할 때, E-step과 M-step에 각각 무엇이 대응됩니까?
2. scVI에서 인코더에 batch 정보를 *입력*하면 $z$가 무엇을 학습하게 되어 batch correction이 실패하는지 설명하세요.
3. 두 방법 모두 over-correction의 위험이 있습니다. 어떤 상황에서 가장 위험한가요?

<details>
<summary>해답 보기</summary>

1. E-step ↔ 소프트 클러스터 책임도 계산. M-step ↔ 클러스터별 ridge 회귀로 batch 효과 추정.
2. 인코더가 batch를 입력으로 받으면 $z$가 batch에 의존해도 됩니다 — 인코더가 그 batch를 *기억*하고, $z$는 batch + 생물학을 함께 인코딩. 결과적으로 $z$ 공간에 batch가 그대로 남음.
3. 도너 간 진짜 생물학적 차이가 있는 경우 (예: 한 도너가 백신 접종 후, 다른 도너가 미접종). 도너를 batch로 처리해 보정하면 그 진짜 차이까지 지움.

</details>
"""
    ),
    md("""---\n다음: `05_clustering_markers.ipynb`\n"""),
]

write_notebook("04_batch.ipynb", batch_cells)


# ===========================================================================
# 05_clustering_markers.ipynb
# ===========================================================================

cluster_cells = [
    md(
        """# 05. Leiden 클러스터링과 Marker Gene

**이 노트북에서 하는 일**
1. 4장 결과(Harmony 보정된 임베딩)에서 Leiden 클러스터링
2. resolution 파라미터 영향 확인
3. 각 클러스터의 marker gene을 Wilcoxon rank-sum test로 찾음
4. heatmap, dotplot으로 시각화
5. `05_clusters.h5ad` 저장

**예상 시간**: 60분

**통계 키워드**: graph modularity, Louvain/Leiden, Wilcoxon rank-sum, multiple testing (BH)
"""
    ),
    md(
        """## 1. 로드
"""
    ),
    code(COMMON_PREAMBLE + """\nadata = sc.read_h5ad(PROCESSED / "04_batch.h5ad")\nprint(adata)\n"""),
    md(
        """## 2. Leiden — modularity 최적화

Leiden (Traag et al. 2019)는 Louvain의 후속. 입력은 그래프, 출력은 노드(=세포) 라벨링. 목적함수는 **modularity**:
$$Q = \\frac{1}{2m} \\sum_{ij} \\left[A_{ij} - \\gamma \\frac{k_i k_j}{2m}\\right] \\delta(c_i, c_j)$$

- $A_{ij}$: 인접행렬 가중치 (sc.pp.neighbors의 connectivities)
- $k_i$: 노드 $i$의 degree
- $\\gamma$: **resolution** 파라미터 — 클수록 클러스터를 잘게 나눔
- $\\delta$: 같은 클러스터면 1

직관: "랜덤 그래프에서 기대되는 것보다 더 많이 연결된 노드들을 한 그룹으로". $\\gamma$가 자유 파라미터 — 통계학 모델 선택과 같은 문제.
"""
    ),
    code(
        """sc.tl.leiden(adata, resolution=0.5, random_state=0)
sc.tl.leiden(adata, resolution=1.0, random_state=0, key_added="leiden_r1")

print(f"resolution=0.5: {adata.obs['leiden'].nunique()} 클러스터")
print(f"resolution=1.0: {adata.obs['leiden_r1'].nunique()} 클러스터")

sc.pl.umap(adata, color=["leiden", "leiden_r1"], legend_loc="on data")
"""
    ),
    md(
        """> **💡 해보기**: resolution=0.2와 2.0도 돌려보고 클러스터 수가 어떻게 변하는지 확인. 적절한 resolution은 후속 단계(6장 annotation)에서 "기대되는 세포타입 수"와 맞춰 정합니다.
"""
    ),
    md(
        """## 3. Marker Gene — 클러스터 vs 나머지 Wilcoxon

각 클러스터의 정체를 알려면 "이 클러스터에서만 높게 발현되는 유전자"를 찾아야 합니다. scanpy 기본 `sc.tl.rank_genes_groups`:
- 메서드: Wilcoxon rank-sum (one-vs-rest)
- 다중검정 보정: Benjamini-Hochberg FDR

> **🧬 통계학 메모**: scRNA-seq 카운트는 NB 분포라 t-test 가정이 깨집니다. Wilcoxon은 분포 가정 없음(순위 기반) → 카운트 데이터의 표준. NB GLM (DESeq2, edgeR) 같은 모수 방법도 가능하나 계산 비용↑.
"""
    ),
    code(
        """sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", use_raw=False)
sc.pl.rank_genes_groups(adata, n_genes=10, sharey=False)
"""
    ),
    code(
        """# 클러스터별 top 5 marker
result = adata.uns['rank_genes_groups']
markers_df = pd.DataFrame({g: result['names'][g][:5] for g in result['names'].dtype.names})
print(markers_df)
"""
    ),
    md(
        """## 4. 시각화 — dotplot, heatmap

dotplot은 클러스터 × 유전자 격자에 각 칸의 (1) 평균 발현(색), (2) 발현 세포 비율(크기)을 함께 보여줍니다.
"""
    ),
    code(
        """sc.pl.rank_genes_groups_dotplot(adata, n_genes=5)
"""
    ),
    code(
        """sc.pl.rank_genes_groups_heatmap(adata, n_genes=3, standard_scale="var")
"""
    ),
    md(
        """## 5. 저장 + 자가검증
"""
    ),
    code(
        """print(f"n_obs                       = {adata.n_obs}")
print(f"n_clusters (resolution=0.5) = {adata.obs['leiden'].nunique()}")
print(f"top marker of cluster 0     = {result['names']['0'][0]}")
print(f"top marker of cluster 1     = {result['names']['1'][0]}")

out = PROCESSED / "05_clusters.h5ad"
adata.write_h5ad(out)
print(f"\\n저장: {out}")
"""
    ),
    md(
        """## 연습문제

1. modularity 식에서 $\\gamma$를 늘리면 왜 클러스터가 잘게 쪼개지는지 직관적으로 설명하세요.
2. Wilcoxon rank-sum 대신 t-test를 쓰면 어떤 위험이 있나요?
3. 한 클러스터에서 top marker가 미토 유전자(`MT-*`)로만 채워졌습니다. 무엇을 잘못한 걸까요?

<details>
<summary>해답 보기</summary>

1. modularity의 첫 항이 "관측된 연결"이고 두 번째 항이 "랜덤 기대값". $\\gamma$를 키우면 기대값이 커져 "기대보다 많이 연결되었다" 판정이 까다로워짐 → 노드 그룹이 작아져야 그 조건을 만족.
2. scRNA-seq 카운트는 NB 분포라 t-test의 정규성·분산 동질성이 깨짐. p-value가 과다 보고됨(false positive↑).
3. 1장 QC에서 미토 컷오프가 약했거나, 죽어가는 세포 한 집단이 별도 클러스터를 형성한 것. QC로 돌아가 임계값을 조여 다시 시작해야 합니다.

</details>
"""
    ),
    md("""---\n다음: `06_annotation.ipynb`\n"""),
]

write_notebook("05_clustering_markers.ipynb", cluster_cells)


# ===========================================================================
# 06_annotation.ipynb
# ===========================================================================

ann_cells = [
    md(
        """# 06. 세포 타입 Annotation — 수동 마커 + CellTypist

**이 노트북에서 하는 일**
1. 5장 결과 로드
2. **수동 라벨링** — 알려진 PBMC marker 사전을 클러스터에 대조해 라벨 부여
3. **CellTypist** 자동 라벨링 (사전학습 다항 로지스틱 회귀)
4. 두 결과를 confusion matrix로 비교
5. `06_annotated.h5ad` 저장

**예상 시간**: 60분

**통계 키워드**: marker-based scoring, multinomial logistic regression (CellTypist 내부), label transfer
"""
    ),
    md(
        """## 1. 로드 + PBMC marker 사전
"""
    ),
    code(COMMON_PREAMBLE + """\nadata = sc.read_h5ad(PROCESSED / "05_clusters.h5ad")\n
PBMC_MARKERS = {
    "T cell (CD4)":   ["CD3D", "CD3E", "CD4", "IL7R"],
    "T cell (CD8)":   ["CD3D", "CD8A", "CD8B"],
    "NK cell":        ["GNLY", "NKG7", "KLRD1"],
    "B cell":         ["CD19", "MS4A1", "CD79A"],
    "Monocyte (CD14)":["CD14", "LYZ", "S100A8"],
    "Monocyte (FCGR3A)": ["FCGR3A", "MS4A7"],
    "Dendritic cell": ["FCER1A", "CST3"],
    "Platelet":       ["PPBP", "PF4"],
}
for ct, ms in PBMC_MARKERS.items():
    print(f"{ct:20s} : {ms}")
"""),
    md(
        """> **🧬 용어 박스**: 위 유전자들은 면역학에서 수십 년간 검증된 PBMC subset marker입니다. 출처는 Seurat/scanpy 공식 튜토리얼 + Azimuth PBMC reference.
"""
    ),
    md(
        """## 2. Marker score 계산

각 세포에서 cell type별 marker 유전자들의 평균 발현(또는 그 z-score)을 점수로 사용. scanpy의 `sc.tl.score_genes`는 control gene set 대비 평균을 차감해 robust한 점수를 줍니다.
"""
    ),
    code(
        """for ct, ms in PBMC_MARKERS.items():
    # 데이터에 실제 있는 유전자만 필터
    present = [g for g in ms if g in adata.var_names]
    sc.tl.score_genes(adata, gene_list=present, score_name=f"score_{ct}", random_state=0)
score_cols = [c for c in adata.obs.columns if c.startswith("score_")]
print(adata.obs[score_cols].describe().round(2))
"""
    ),
    code(
        """sc.pl.umap(adata, color=score_cols, ncols=3)
"""
    ),
    md(
        """## 3. 클러스터별로 가장 높은 score를 라벨로 부여
"""
    ),
    code(
        """# 클러스터 × 세포타입 평균 score
mean_score = adata.obs.groupby("leiden", observed=True)[score_cols].mean()
mean_score.columns = [c.replace("score_", "") for c in mean_score.columns]
print(mean_score.round(2))

# 각 클러스터의 argmax = 라벨
cluster_to_label = mean_score.idxmax(axis=1).to_dict()
print("\\n자동 라벨:")
for k, v in cluster_to_label.items():
    print(f"  cluster {k} → {v}")

adata.obs["cell_type_manual"] = adata.obs["leiden"].map(cluster_to_label).astype("category")
sc.pl.umap(adata, color="cell_type_manual", legend_loc="on data")
"""
    ),
    md(
        """> **💡 해보기**: 위 라벨링이 잘못된 클러스터(점수 차이가 작거나 어색한 라벨)가 있으면 dotplot으로 marker 발현을 직접 확인하세요. `sc.pl.dotplot(adata, var_names=PBMC_MARKERS, groupby='leiden')`.
"""
    ),
    md(
        """## 4. CellTypist — 사전학습 자동 라벨링

CellTypist (Domínguez Conde et al. 2022)는 사전 학습된 **다항 로지스틱 회귀** 모델로 세포별 라벨을 예측합니다.
- 입력: log-normalized expression
- 모델: $P(\\text{label}|x) = \\mathrm{softmax}(Wx + b)$
- 학습: 수백만 세포 규모 reference로 cross-entropy 최소화
- 출력: 세포별 라벨 + 확률 + majority voting

PBMC에는 `Immune_All_Low.pkl` 모델이 표준.
"""
    ),
    code(
        """import celltypist
from celltypist import models

models.download_models(model="Immune_All_Low.pkl")
model_ct = models.Model.load(model="Immune_All_Low.pkl")
print(model_ct)
"""
    ),
    code(
        """# CellTypist는 .X가 log1p normalized 상태(target_sum=1e4)이길 요구합니다.
# 3장 sc.pp.scale이 .X를 z-score로 덮어썼으므로, 2장에서 백업한 layers['log1p']를 복원.
adata_ct = adata.copy()
adata_ct.X = adata_ct.layers["log1p"].copy()

predictions = celltypist.annotate(
    adata_ct,
    model="Immune_All_Low.pkl",
    majority_voting=True,
    over_clustering="leiden",
)
# 결과(라벨 컬럼)를 원본 adata.obs에 그대로 옮겨 적기 — UMAP 좌표·다른 컬럼은 보존
adata.obs["predicted_labels"] = predictions.predicted_labels["predicted_labels"].astype("category").values
adata.obs["majority_voting"] = predictions.predicted_labels["majority_voting"].astype("category").values
print(adata.obs[["majority_voting", "predicted_labels"]].head())
sc.pl.umap(adata, color=["cell_type_manual", "majority_voting"], wspace=0.6)
"""
    ),
    md(
        """## 5. 두 라벨링 비교
"""
    ),
    code(
        """confusion = pd.crosstab(adata.obs["cell_type_manual"], adata.obs["majority_voting"])
print(confusion)
"""
    ),
    md(
        """일치하지 않는 칸을 보세요. 보통:
- 수동: "T cell (CD4)" / CellTypist: "Tcm" or "Tem" — CellTypist가 더 세밀
- 수동에서 한 덩어리로 본 클러스터가 CellTypist에서는 여러 subtype으로 갈라짐

각 방법의 trade-off:
- 수동: 해석 가능, marker 사전이 부정확하거나 누락되면 망함
- CellTypist: 더 세밀, 자기 데이터의 reference 범위 밖이면 잘못된 confident label
"""
    ),
    md(
        """## 6. 저장 + 자가검증
"""
    ),
    code(
        """print(f"n_obs                            = {adata.n_obs}")
print(f"unique cell_type_manual          = {adata.obs['cell_type_manual'].nunique()}")
print(f"unique majority_voting (CT)      = {adata.obs['majority_voting'].nunique()}")
print(f"agreement count                  = {(adata.obs['cell_type_manual'].astype(str) == adata.obs['majority_voting'].astype(str)).sum()}")

out = PROCESSED / "06_annotated.h5ad"
adata.write_h5ad(out)
print(f"\\n저장: {out}")
"""
    ),
    md(
        """## 연습문제

1. 수동 marker 기반 라벨링이 실패하는 두 가지 시나리오를 적으세요.
2. CellTypist의 다항 로지스틱 회귀가 "데이터에 새로운 세포타입이 있을 때" 어떻게 반응합니까? 확률 분포의 모양을 상상해 설명하세요.
3. 두 방법의 일치도(confusion matrix 대각선 비율)가 매우 낮다면 어떤 행동을 취해야 합니까?

<details>
<summary>해답 보기</summary>

1. (a) marker 유전자가 데이터에 부재(샘플링·QC로 제거). (b) marker가 여러 세포타입에서 공유돼 변별력 부족 (예: CD3D는 모든 T cell + NKT까지).
2. softmax는 확률을 1로 정규화 → 어떤 라벨에든 확률을 부여함. 새로운 세포타입은 가장 비슷한 기존 라벨에 "어쩔 수 없이" 배정되며 max prob가 낮아짐. `predicted_labels`의 prob threshold를 보고 'Unknown'으로 처리할 수 있음.
3. (a) marker 사전을 데이터에 맞춰 수정. (b) clustering resolution을 조정해 cluster-level mapping을 재시도. (c) CellTypist reference가 이 조직에 적합한지 확인 (Immune_All_Low는 PBMC 전용).

</details>
"""
    ),
    md("""---\n다음: `07_trajectory.ipynb`\n"""),
]

write_notebook("06_annotation.ipynb", ann_cells)


# ===========================================================================
# 07_trajectory.ipynb
# ===========================================================================

traj_cells = [
    md(
        """# 07. Trajectory Inference — PAGA + Diffusion Pseudotime

**데이터셋 전환**: 이 장은 6장까지 쓰던 PBMC가 아니라 **Paul15** (생쥐 골수 조혈 데이터)를 씁니다. PBMC는 분화 과정이 거의 끝난 성숙 면역세포라 trajectory가 의미 없음. Paul15는 줄기세포 → 다양한 혈구로의 분화 과정을 담고 있어 trajectory 분석의 교과서 데이터.

**이 노트북에서 하는 일**
1. `sc.datasets.paul15()` 로드
2. 표준 전처리 (정규화, PCA, neighbors, UMAP)
3. **PAGA** — 클러스터를 노드로 한 그래프 추상화
4. **Diffusion Pseudotime (DPT)** — 그래프 라플라시안 고유벡터 기반 시간 좌표
5. `07_trajectory.h5ad` 저장

**예상 시간**: 60분

**통계 키워드**: graph abstraction, graph Laplacian eigendecomposition, diffusion distance, pseudotime
"""
    ),
    md(
        """## 1. 로드 + 표준 전처리
"""
    ),
    code(COMMON_PREAMBLE + """\nadata = sc.datasets.paul15()\nprint(adata)\n"""),
    code(
        """# Paul15는 이미 부분 처리됨. 표준 파이프라인을 짧게 적용.
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, flavor="cell_ranger")
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=30, random_state=0)
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=20, random_state=0)
sc.tl.umap(adata, random_state=0)

print(adata)
"""
    ),
    code(
        """sc.pl.umap(adata, color="paul15_clusters")
"""
    ),
    md(
        """위 그림에서 색깔이 줄지어 변하는 게 보입니다 — 분화 경로의 시각적 단서.
"""
    ),
    md(
        """## 2. PAGA — Partition-based Graph Abstraction

PAGA (Wolf et al. 2019)는 클러스터들 사이의 연결 강도를 추정해 "어느 클러스터가 어느 클러스터와 이어지는가"의 큰 그림을 그립니다.

알고리즘:
1. 각 세포-세포 그래프(이미 neighbors로 만들어짐)에서 클러스터 라벨을 묶음
2. 클러스터 $i$-$j$ 사이 PAGA edge weight = "$i$와 $j$ 클러스터 사이의 관측된 연결 수 / 랜덤 기대값"
3. weight threshold 이상의 edge만 남겨 시각화

직관: clustering의 분산 분석 + post-hoc network construction.
"""
    ),
    code(
        """sc.tl.paga(adata, groups="paul15_clusters")
sc.pl.paga(adata, threshold=0.2, show=True)
"""
    ),
    code(
        """# PAGA 위치를 UMAP에 투영
sc.pl.paga_compare(adata, threshold=0.2, basis="umap", legend_fontsize=7)
"""
    ),
    md(
        """## 3. Diffusion Pseudotime — 시간 좌표

**아이디어**: 그래프 위의 "확산 거리"는 두 노드 사이를 랜덤워크로 갔다올 때의 평균 시간 같은 양. 그래프 라플라시안의 고유벡터로 표현 가능.

DPT (Haghverdi et al. 2016):
1. neighbor graph의 전이행렬 $T$
2. $T$의 고유값-고유벡터 분해
3. 1번 비등방 고유벡터를 "다양체 위의 첫 번째 의미 있는 좌표"로 사용 → pseudotime

**시작점**(root cell)을 사용자가 지정해야 함 — 분화의 시작인 줄기세포 클러스터에서 한 세포를 골라줍니다.
"""
    ),
    code(
        """# Paul15의 줄기세포 클러스터 = '7MEP' (myeloid progenitor의 초기)
sc.tl.diffmap(adata, random_state=0)
adata.uns["iroot"] = np.flatnonzero(adata.obs["paul15_clusters"] == "7MEP")[0]
sc.tl.dpt(adata)
sc.pl.umap(adata, color="dpt_pseudotime", color_map="viridis")
"""
    ),
    md(
        """색이 노란색(낮은 pseudotime) → 보라색(높은 pseudotime)으로 흐르는 방향이 분화의 시간 순서.

> **🧬 통계학 메모**: diffmap의 첫 비등방 고유벡터를 pseudotime으로 쓰는 건 spectral embedding과 같은 수학. 라플라시안의 0이 아닌 가장 작은 고유값에 대응하는 고유벡터가 데이터 위의 "가장 부드러운 1D 좌표".
"""
    ),
    md(
        """## 4. PAGA 경로 따라 유전자 변화 보기
"""
    ),
    code(
        """# 두 가지 marker가 pseudotime에 따라 어떻게 변하는지
sc.pl.umap(adata, color=["Gata1", "Mpo"], color_map="viridis")
"""
    ),
    md(
        """`Gata1`은 적혈구계 marker, `Mpo`는 골수계 marker. UMAP에서 두 경로가 다른 방향으로 발현된다면 분화 분기를 보고 있는 것.
"""
    ),
    md(
        """## 5. 저장 + 자가검증
"""
    ),
    code(
        """print(f"n_obs                  = {adata.n_obs}")
print(f"n_clusters             = {adata.obs['paul15_clusters'].nunique()}")
print(f"mean dpt_pseudotime    = {float(adata.obs['dpt_pseudotime'].mean()):.4f}")
print(f"root cell idx          = {adata.uns['iroot']}")

out = PROCESSED / "07_trajectory.h5ad"
adata.write_h5ad(out)
print(f"\\n저장: {out}")
"""
    ),
    md(
        """## 연습문제

1. PAGA edge weight가 1보다 크다는 것은 무슨 뜻인가요? (랜덤 기대값과 비교)
2. DPT의 root cell을 줄기세포 클러스터가 아닌 임의 위치로 잡으면 pseudotime의 부호와 절대값이 어떻게 바뀌나요?
3. UMAP에서 두 클러스터가 가까이 보이지만 PAGA에서는 연결이 없다면, 어떤 해석이 가능한가요?

<details>
<summary>해답 보기</summary>

1. 두 클러스터가 "랜덤 그래프에서 기대되는 것보다 더 많이 이웃 관계로 연결"되었다는 뜻 → 생물학적 연속성 가능성.
2. 부호가 반전될 수 있음(라플라시안 고유벡터의 부호 자유도). 절대값의 *순서*는 보존되지만 absolute scale은 의미 없음.
3. UMAP은 거리 보존이 약함(cross-entropy는 ordinal 제약). PAGA는 더 robust한 그래프 기반 측정이므로 "시각적으로 가까워 보여도 실제 연결 없음"을 신뢰. 더 면밀히 확인하려면 두 클러스터 사이 세포의 marker continuum 확인.

</details>
"""
    ),
    md("""---\n다음: `08_capstone.ipynb` (Phase 3에서 작성)\n"""),
]

write_notebook("07_trajectory.ipynb", traj_cells)

print("\nPhase 2 노트북 작성 완료.")
