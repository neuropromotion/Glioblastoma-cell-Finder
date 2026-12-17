# Данные

Neftel, Darmanis и Choudhury вместе с аннотацией взяты из [weizmann](https://www.weizmann.ac.il/sites/3CA/brain).

| Набор | Источник и роль |
|---|---|
| Neftel | [Neftel et al., Cell, 2019](https://doi.org/10.1016/j.cell.2019.06.024). 10X UMI и Smart-seq2 TPM |
| Darmanis | [Darmanis et al., Cell Reports, 2017](https://www.sciencedirect.com/science/article/pii/S2211124717314626). TPM |
| Choudhury / менингиома | [Choudhury et al., Nature Genetics, 2022](https://www.nature.com/articles/s41588-022-01061-8). Используется для проверки на обычной опухоли, не GBM. |
| Cancer1 | [10x Genomics, Human Glioblastoma](https://cf.10xgenomics.com/samples/cell-exp/4.0.0/Parent_SC3v3_Human_Glioblastoma/Parent_SC3v3_Human_Glioblastoma_web_summary.html). |
| Cancer2 | [Cancer Cell, 2022](https://doi.org/10.1016/j.ccell.2022.02.016), [GEO GSE173278](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173278). Шумный, использовать с осторожностью.|
| GSE259378 | [Статья и GEO GSE259378](https://pmc.ncbi.nlm.nih.gov/articles/PMC13103889/). Дополнительные GBM/NSVZ данные; NSVZ используется как здоровый референс на уровне образца. |
| Здоровые референсы | [Allen Human Multiple Cortical Areas SMART-seq](https://brain-map.org/our-research/cell-types-taxonomies/cell-types-database-rna-seq-data/human-multiple-cortical-areas-smart-seq) и [10x Frozen Human Healthy Brain Tissue](https://www.10xgenomics.com/datasets/frozen-human-healthy-brain-tissue-3-k-1-standard-1-0-0). Allen-датасет очень большой и плохо читается.|

# Ноутбуки

1. [GBM_feature_comparison.ipynb](GBM_feature_comparison.ipynb) -- сравнивает признаки chr7/chr10, их распределения и устойчивость при снижении покрытия, изменении масштаба и пропуске генов.
2. [GBM_annotated_Neftel_Darmanis.ipynb](GBM_annotated_Neftel_Darmanis.ipynb) -- проверяет распределения признаков по авторским меткам Neftel и Darmanis, включая разрез по пациентам и протоколам. Это анализ самих признаков на конкретных размеченных данных.
3. [GBM_model_evaluation_summary.ipynb](GBM_model_evaluation_summary.ipynb) --  актуальное сравнение пяти моделей с классами `malignant`, `non-malignant` и `uncertain`. Здесь описаны формулы score, входные признаки, численные пороги, правила Guarded LR и Guarded GMM, метрики по датасетам, клеточным типам и пациентам.
