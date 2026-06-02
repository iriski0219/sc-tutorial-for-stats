# 용어집 (Glossary)

이 자료에 등장하는 생물학·기술 용어를 알파벳 순으로 정리했습니다. 노트북 본문의 🧬 박스에서 처음 마주칠 때 정의를 함께 보고, 나중에 다시 확인하고 싶을 때 여기로 돌아오세요.

> 표기 규칙: **영문 원어 (한국어 의역)** — 정의

---

## A

**AnnData (annotated data matrix)** — scanpy 생태계의 핵심 데이터 객체. (n_cells × n_genes) 카운트 행렬 `X`와 세포·유전자 메타데이터(`obs`, `var`), 다차원 임베딩(`obsm`, `varm`), 기타 분석 결과(`uns`)를 한 객체에 묶어 보관합니다. pandas DataFrame의 single-cell 확장판이라 생각하면 됩니다.

## B

**Barcode (cell barcode)** — 10x Chromium 비드에 처음부터 붙어 있는 짧은(보통 16bp) 무작위 DNA 서열. 같은 방울 안의 모든 mRNA가 이 바코드를 공유하므로, 시퀀싱 후 "이 read는 어느 세포에서 왔는지"를 복원하는 키가 됩니다.

**Batch effect** — 동일한 생물학적 조건의 세포라도 측정 시기·기기·도너·시약 lot이 다르면 발현 패턴이 체계적으로 달라지는 현상. 4장에서 Harmony·scVI로 보정합니다.

**BH (Benjamini-Hochberg)** — multiple testing correction의 표준. False Discovery Rate(FDR)를 제어. `sc.tl.rank_genes_groups`의 기본 p-value 보정.

**Bulk RNA-seq** — 조직 한 덩어리를 통째로 갈아서 모든 mRNA를 합쳐 시퀀싱한 결과. 세포 단위 정보가 평균으로 뭉개집니다 — single-cell이 풀고자 하는 한계.

## C

**Cell** — 생명체의 기본 단위. scRNA-seq의 측정 단위이자 우리 데이터의 "행".

**Cell type** — 형태·기능·발현 패턴이 비슷한 세포들의 묶음. PBMC 안에는 T cell, B cell, NK cell, monocyte, dendritic cell 등이 있습니다. 6장에서 클러스터에 라벨링.

**CellTypist** — 사전학습된 다항 로지스틱 회귀 모델로 세포별 라벨을 예측하는 도구. PBMC에는 `Immune_All_Low.pkl` 모델이 표준. softmax 출력 → 확률 + 라벨.

**Central dogma** — DNA → RNA → 단백질로 정보가 흐른다는 분자생물학의 기본 원리. scRNA-seq은 이 중 RNA 단계를 측정합니다.

**Connectivities** — `sc.pp.neighbors`가 만든 가중 인접 행렬 (`adata.obsp['connectivities']`). UMAP·Leiden이 이 그래프 위에서 동작합니다.

**Count matrix** — (세포 × 유전자) 정수 행렬. 각 entry는 한 세포에서 한 유전자가 만들어낸 mRNA 분자 수(UMI count).

## D

**Diffmap (Diffusion Map)** — 그래프 라플라시안의 비등방 고유분해로 얻는 저차원 표현. 확산 거리를 보존. DPT의 기반.

**Donor** — 검체를 제공한 사람(또는 동물 개체). 같은 도너에서 채취한 세포끼리는 유전체가 같고, 도너 간에는 유전 + 채취 시점 차이로 batch effect의 주요 원천이 됩니다.

**Doublet** — 한 방울에 세포가 2개 들어가 두 세포의 mRNA가 한 바코드로 섞여 측정된 경우. 평균 발현 패턴이 가짜 중간 세포로 보여 클러스터링을 망칩니다. Scrublet 등으로 탐지·제거.

**DPT (Diffusion Pseudotime)** — neighbor graph의 라플라시안 고유벡터를 시간 좌표로 사용. root cell(시작점)에서 각 세포까지의 확산 거리. 7장 주제. Haghverdi et al. 2016.

## E

**ELBO (Evidence Lower BOund)** — variational inference의 목적함수. $\\log p(x) \\geq \\mathbb{E}_q[\\log p(x|z)] - \\mathrm{KL}(q \\| p)$. scVI 학습에서 최대화.

**EM algorithm** — Expectation-Maximization. mixture model 학습 표준. Harmony는 본질적으로 일반화된 EM (E=클러스터 책임도, M=batch 회귀).

## F

**filtered_feature_bc_matrix.h5** — cellranger(10x 정렬·정량 파이프라인)가 만든 `.h5` 파일. EmptyDrops 등의 알고리즘으로 "실제 세포일 가능성이 높은" 바코드만 골라낸 결과.

**FDR (False Discovery Rate)** — 다중검정에서 거짓 양성 비율. BH 보정으로 제어.

## G

**Gene** — DNA 안에 적힌 "무엇을 만들어라"는 정보 단위. 사람은 약 20,000개.

**Gene expression (유전자 발현)** — 어떤 유전자가 켜져서 mRNA를 만들어내고 있는 정도.

**Graph Laplacian** — $L = D - W$ 또는 정규화 형태. 그래프의 "spectral" 성질을 담은 행렬. 라플라시안의 작은 고유값들이 그래프 위의 부드러운 좌표.

## H

**Harmony (harmonypy)** — PCA 임베딩에서 (1) 소프트 클러스터링 → (2) 클러스터 내 ridge 회귀로 batch 효과 제거를 반복하는 batch correction. EM 알고리즘의 일반화. Korsunsky et al. 2019. 4장 주제.

**HVG (highly variable gene)** — 세포들 사이에서 발현 분산이 큰 유전자. 2장에서 평균-분산 회귀로 선택. PCA·클러스터링은 보통 HVG만 사용.

## I

**Iroot** — DPT의 시작점 세포 인덱스. `adata.uns["iroot"]`에 저장. 보통 분화의 시작인 줄기세포에서 골라줌.

## K

**KL divergence (Kullback-Leibler)** — 두 분포 간 거리(비대칭). VAE의 ELBO에서 prior와 posterior의 차이로 등장.

**k-NN graph** — k-Nearest Neighbor graph. 각 세포에서 가장 가까운 k개와 연결. UMAP·Leiden·DPT 모두 이 그래프 위에서 동작.

## L

**Leiden** — Louvain의 후속 그래프 클러스터링. modularity 최적화. resolution 파라미터로 세분화 정도 조절. Traag et al. 2019.

**Library size** — 한 세포의 총 UMI 수 (= `total_counts`). 세포 크기·포획 효율·시퀀싱 깊이의 함수. 정규화의 분모.

**log1p** — $x \\mapsto \\log(1+x)$. count 데이터의 분산 안정화 변환. NB 분포의 mean-variance 관계를 부드럽게.

**LISI (Local Inverse Simpson's Index)** — batch correction 평가 메트릭. 각 세포 주변 이웃에서 batch 다양성 측정. 클수록 batch가 잘 섞임.

**LOESS** — local regression. HVG 선택의 평균-분산 곡선을 추정.

## M

**MAD (Median Absolute Deviation)** — $\\mathrm{median}(|x_i - \\mathrm{median}(x)|)$. outlier에 robust한 분산 추정. QC에서 임계값 설정에 사용.

**Marker gene** — 특정 세포타입에서만 또는 특정 클러스터에서만 높게 발현되는 유전자. annotation의 단서. 5장에서 Wilcoxon으로 통계적으로 발굴.

**Mitochondrial gene (미토콘드리아 유전자)** — 세포 안 발전소 격인 mitochondria에서 발현. 사람은 13개, 유전자 심볼이 `MT-`로 시작. 세포 손상 시 비율이 높아져 QC 지표로 사용.

**Modularity** — 그래프 클러스터링의 목적함수. $Q = \\frac{1}{2m}\\sum_{ij}[A_{ij} - \\gamma \\frac{k_ik_j}{2m}]\\delta(c_i, c_j)$. resolution $\\gamma$가 클수록 세분화. Leiden·Louvain의 기반.

**mRNA (messenger RNA)** — DNA의 유전자 정보를 베껴 단백질 합성장으로 운반하는 RNA. scRNA-seq이 직접 카운트하는 분자.

## N

**Neighbor graph** — 세포-세포 k-NN 그래프. PCA 공간에서 계산 → `adata.obsp['connectivities']`.

**Negative Binomial (NB)** — scRNA-seq 카운트의 표준 분포 모델. Poisson + overdispersion. $\\mathrm{Var}(X) = \\mu + \\alpha\\mu^2$. scVI·DESeq2 등이 가정.

## P

**PAGA (Partition-based Graph Abstraction)** — 클러스터를 노드로, 클러스터간 그래프 연결을 edge로 추상화. Wolf et al. 2019. 7장에서 trajectory의 큰 그림.

**Paul15** — 생쥐 골수 조혈 single-cell 데이터셋 (Paul et al. 2015). 줄기세포 → 다양한 혈구 분화 경로 포함. trajectory 분석의 교과서.

**PBMC (peripheral blood mononuclear cell)** — 사람 말초혈액에서 적혈구·혈소판을 제거하고 남은 단핵 세포 집단. 면역 분석의 표준 데이터셋.

**PCA (Principal Component Analysis)** — centered SVD. scRNA-seq에서는 HVG에 z-score 적용 후 PCA. 보통 30~50차원으로 차원축소 후 다른 모든 단계의 입력.

**PC** — Principal Component. PCA의 출력 축.

**Pseudotime** — 분화 과정의 추정된 시간 좌표. DPT, slingshot, monocle 등이 계산. 절대 시간이 아닌 ordinal scale.

## R

**random_state** — stochastic 알고리즘의 시드. scanpy의 모든 stochastic 함수가 받음. 재현성을 위해 모든 호출에 명시.

**rank_genes_groups** — `sc.tl.rank_genes_groups`. 클러스터 vs 나머지 marker DE. 기본은 Wilcoxon rank-sum + BH 보정.

**Read** — 시퀀싱 기기가 출력하는 한 조각의 서열 데이터. UMI로 분자 단위로 합산해야 진짜 발현량.

**Resolution** — Leiden의 $\\gamma$ 파라미터. 클러스터 세분화 정도. 0.5~1.5가 흔한 범위.

**Ridge regression** — L2 penalized linear regression. Harmony의 batch 효과 추정 단계에서 사용.

## S

**Scanorama** — 데이터셋 간 panorama-style 매칭으로 batch correction. Harmony·scVI보다 덜 표준화.

**scanpy** — single-cell 분석의 Python 표준 라이브러리. anndata와 함께 scverse 생태계의 중심.

**Scree plot** — PCA의 explained variance ratio를 PC 번호 순으로 그린 그림. elbow로 PC 수 결정.

**Scrublet** — doublet 탐지 알고리즘. simulated doublet + PCA + k-NN 기반 anomaly score. Wolock et al. 2019.

**scRNA-seq (single-cell RNA sequencing)** — 한 세포씩 따로 mRNA 발현을 측정하는 기술. 본 자료의 주제.

**scVI** — single-cell Variational Inference. Negative Binomial likelihood + Variational Autoencoder로 latent representation 학습. batch 공변량을 디코더에만 입력해 batch-free latent 확보. Lopez et al. 2018.

**Seurat** — single-cell 분석의 R 표준 라이브러리. scanpy와 양대산맥. HVG의 `seurat_v3` flavor는 Seurat 방식을 Python에서 재구현.

**Size factor** — 정규화의 분모. 보통 세포의 total count 또는 median 정규화. NB GLM에서 offset.

**Sparse matrix** — 대부분의 entry가 0인 행렬. scRNA-seq 카운트 행렬은 보통 90% 이상이 0이라 scipy CSR/CSC로 저장.

**Spectral embedding** — 그래프 라플라시안의 작은 고유값에 대응하는 고유벡터로 만든 저차원 표현. diffmap의 수학적 기반.

## T

**Trajectory inference** — 세포들의 분화 경로를 데이터로부터 추정. 7장 주제. PAGA·DPT·slingshot·Palantir 등 다양.

**t-SNE** — t-distributed Stochastic Neighbor Embedding. UMAP 이전의 표준 시각화. scanpy도 지원하나 UMAP을 권장.

## U

**UMAP (Uniform Manifold Approximation and Projection)** — neighbor graph를 cross-entropy 손실로 2D 임베딩. t-SNE의 후속, global 구조 더 보존. McInnes et al. 2018.

**UMI (unique molecular identifier)** — 10x 비드가 mRNA를 잡을 때 분자마다 붙는 짧은(10–12bp) 무작위 바코드. PCR 증폭 후에도 분자 단위 카운트 가능하게 함.

## V

**VAE (Variational Autoencoder)** — 인코더 $q(z|x)$ + 디코더 $p(x|z)$ + 정규화 prior $p(z)$. ELBO 최대화로 학습. scVI의 기반.

## W

**Wilcoxon rank-sum test** — 분포 가정 없는 두 표본 비교. 순위 기반. scRNA-seq marker DE의 표준. `sc.tl.rank_genes_groups`의 기본.

## Z

**z-score** — $(x - \\mu)/\\sigma$ 표준화. `sc.pp.scale`. PCA 전에 적용해 분산이 큰 소수 유전자가 PC를 지배하는 걸 방지.

---

> 빠진 용어가 있으면 노트북 본문의 🧬 박스를 참고하거나 [scanpy 공식 문서](https://scanpy.readthedocs.io)와 [scverse glossary](https://scverse.org)를 참고하세요.
