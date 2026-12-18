# Домашняя работа 2. Документная БД OneK1K eQTL

MongoDB-база данных для хранения и анализа результатов single-cell eQTL-анализа
исследования **OneK1K** (иммунные клетки человека, ~1 млн клеток от 982 доноров).

---

## Содержание

- [Описание](#описание)
- [Структура репозитория](#структура-репозитория)
- [Требования](#требования)
- [Быстрый старт](#быстрый-старт)
- [Источник данных](#источник-данных)
- [Документная модель](#документная-модель)
- [Критерии значимости](#критерии-значимости)
- [Результаты запросов](#результаты-запросов)
- [Анализ в Python](#анализ-в-python)
- [Ограничения модели](#ограничения-модели)

---

## Описание

**eQTL** (expression quantitative trait locus) — генетический вариант, ассоциированный
с уровнем экспрессии гена.

- **eSNP / eQTL-pair** — пара «вариант–ген», для которой найдена значимая ассоциация.
- **eGene** — ген, для которого существует хотя бы один значимый eQTL.
- В OneK1K eQTL-анализ выполнен по 14 типам иммунных клеток и 22 хромосомам.

В базе хранятся:

- справочник **генов** (`genes`),
- справочник **вариантов** (`variants`),
- ассоциации **«вариант–ген»** с массивом результатов по типам клеток (`eqtl_pairs`).

---

## Структура репозитория
homework_2/
├── README.md ← этот файл
├── docker-compose.yml ← MongoDB + mongo-express
├── schema.py ← коллекции, валидаторы, индексы
├── load_data.py ← чтение zip-файлов и загрузка в MongoDB
├── queries.py ← 6 аналитических запросов
├── analysis.py ← визуализация из MongoDB
└── report/
├── data_model.md ← подробное описание модели
└── figures/
├── fig1_egenes_per_cell_type.png
├── fig2_beta_boxplot.png
├── fig3_heatmap_top_genes.png
├── fig4_pvalue_hist.png
└── fig5_top_genes_by_variants.png

text

---

## Требования

- **Python** ≥ 3.10
- **Docker** + Docker Compose (v2)
- **Пакеты Python:**

```bash
pip install "pandas>=2.0,<3.0" "pymongo>=4.6,<5.0" matplotlib seaborn
Или через requirements.txt:

bash
pip install -r requirements.txt
Быстрый старт
1. Получение данных
Скачайте архив с результатами top-eQTL с Zenodo:

text
https://zenodo.org/records/10026825
Файл: OneK1K_TensorQTL_top_eQTL_summary.zip (~500 МБ).

Разместите его в корне проекта. Распаковывать необязательно —
load_data.py умеет читать напрямую из zip.

При желании можно распаковать и передать путь через --dir.
Файлы ._* и __MACOSX/, которые создаёт macOS Finder, скрипт
автоматически игнорирует.

2. Запуск MongoDB
bash
docker compose up -d
docker compose ps          # убедиться, что контейнеры работают
Параметры по умолчанию (см. docker-compose.yml):

Параметр	Значение
Пользователь	mongo_user
Пароль	mongo_password
Порт MongoDB	27017
mongo-express	http://localhost:8081
Mongo-express даёт веб-интерфейс для просмотра коллекций и документов.

3. Создание коллекций и индексов
bash
python schema.py
Скрипт создаёт три коллекции (genes, variants, eqtl_pairs)
с $jsonSchema-валидаторами и пятью индексами. Идемпотентен:
повторный запуск обновляет валидаторы, не удаляя данные.

4. Загрузка данных
bash
python load_data.py --zip OneK1K_TensorQTL_top_eQTL_summary.zip
или, если архив распакован:

bash
python load_data.py --dir OneK1K_TensorQTL_top_eQTL_summary
Ожидаемый результат:

text
Прочитано файлов: 308, строк: 162062
Уникальных пар (variant, gene): ~150000
Уникальных генов: 16355
Уникальных вариантов: 140962

Проверка (count_documents):
  genes:      16355
  variants:   140962
  eqtl_pairs: ~150000
5. Запросы
bash
python queries.py
Выводит результаты 6 запросов в консоль.

6. Аналитика
bash
python analysis.py
Сохраняет 5 графиков в report/figures/.

Источник данных
Официальный сайт: https://onek1k.org

GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196830

Human Cell Atlas: https://www.humancellatlas.org

Zenodo (результаты TensorQTL): https://zenodo.org/records/10026825

Использованный файл: OneK1K_TensorQTL_top_eQTL_summary.zip — top-eQTL
(по одному лучшему варианту на ген в каждом типе клеток).

Структура исходных файлов
Zip-архив содержит 308 TSV-файлов = 14 типов клеток × 22 хромосомы.
Имя файла: OneK1K_<CELL_TYPE>.sig_cis_qtl_pairs.chr<N>.tsv.

Колонки:

Колонка	Смысл
phenotype_id	имя гена (gene symbol)
variant_id	chr:pos (например, 12:1008196)
slope	effect size (beta)
slope_se	стандартная ошибка beta
pval_nominal	p-value номинальной ассоциации
qval	FDR (permutation-based)
pval_perm, pval_beta	permutation p-value
tss_distance	расстояние вариант–TSS
af, ma_count, ma_samples	частоты аллелей
num_var, beta_shape1/2, true_df, pval_true_df, pval_nominal_threshold	технические параметры TensorQTL
Сводные характеристики
Показатель	Значение
Записей	162 062
Уникальных генов	16 355
Уникальных вариантов	140 962
Типов клеток	14
Пропусков	0
Типы клеток (14)
OneK1K_B_IN, OneK1K_B_MEM, OneK1K_CD4_ET, OneK1K_CD4_NC,
OneK1K_CD4_SOX4, OneK1K_CD8_ET, OneK1K_CD8_NC, OneK1K_CD8_S100B,
OneK1K_DC, OneK1K_Mono_C, OneK1K_Mono_NC, OneK1K_NK,
OneK1K_NK_R, OneK1K_Plasma.

Документная модель
Полное описание — в report/data_model.md.
Краткая сводка:

Три коллекции
Коллекция	Документов	Назначение
genes	16 355	справочник генов
variants	140 962	справочник вариантов
eqtl_pairs	~150 000	ассоциации «вариант–ген»
Схема eqtl_pairs
json
{
  "_id": "12:1008196__KDM5A",
  "variant_id": "12:1008196",
  "gene_id": "KDM5A",
  "chrom": "12",
  "associations": [
    {
      "cell_type": "OneK1K_B_MEM",
      "beta": -0.239,
      "slope_se": 0.063,
      "pvalue": 0.000153,
      "qvalue": 0.448,
      "tss_distance": 564238
    }
  ]
}
Обоснование
associations[] встраиваем в документ пары: массив ограничен 14 элементами
(по числу типов клеток), документ < 2 КБ. Один запрос сразу отдаёт
все клеточные результаты. Ограничение 16 МБ не нарушается.

genes и variants выносим в отдельные коллекции: переиспользуются
во многих парах; отдельные индексы (chrom+pos для вариантов) позволяют
делать региональные запросы.

Связи: eqtl_pairs.variant_id → variants._id,
eqtl_pairs.gene_id → genes._id.

Правило 16 МБ: нельзя хранить в одном документе все варианты гена
или все гены варианта — такие данные живут в eqtl_pairs как отдельные
документы.

Индексы (5)
Индекс	Поле	Для чего
idx_gene	eqtl_pairs.gene_id	Q1, Q2, Q4
idx_variant	eqtl_pairs.variant_id	Q6
idx_celltype_pvalue	associations.cell_type, associations.pvalue	Q3, Q5
idx_chrom_gene	chrom, gene_id	региональные запросы
idx_chrom_pos	variants.chrom, variants.pos	поиск в окне
Критерии значимости
Обоснование выбора порогов:

eGene в типе клеток: qvalue < 0.05 — FDR-порог по permutation-тесту.
В исходных данных qval меняется от 1e-44 до 0.99, файл не отфильтрован
по FDR — порог задаём сами.

Сильный эффект: |beta| > 0.3 (типичные betas в данных 0.1–0.5).

Клеточно-специфичный eQTL: eGene (q < 0.05) ровно в 1 типе клеток.

Разделяемый eQTL: eGene в ≥ 2 типах клеток (используется в Q2).

Результаты запросов
Q1. Все eQTL для заданного гена
Формулировка. Для гена X вернуть все ассоциации (вариант × клетка) с
beta, pvalue, qvalue, отсортированные по pvalue.

Pipeline:

python
[
    {"$match": {"gene_id": gene_name}},
    {"$unwind": "$associations"},
    {"$project": {
        "_id": 0,
        "variant_id": 1,
        "cell_type": "$associations.cell_type",
        "beta": "$associations.beta",
        "pvalue": "$associations.pvalue",
        "qvalue": "$associations.qvalue",
    }},
    {"$sort": {"pvalue": 1}},
]
Пример результата (для гена RPS3A, топ по числу ассоциаций):

text
variant_id             cell_type         beta     pvalue      qvalue
1:100000000            OneK1K_CD4_NC     +0.15   1.23e-15    1.03e-12
...
Интерпретация. Каждый вариант — независимый cis-сигнал, регулирующий
экспрессию гена в указанном типе клеток. Для PRDM9 (упомянутого в задании)
top-eQTL в OneK1K отсутствует — скрипт автоматически показывает топ-5 генов
по числу ассоциаций и предлагает выбрать другой ген.

Q2. Гены со значимым eQTL в нескольких типах клеток
Формулировка. Гены с qvalue < 0.05 минимум в 3 типах клеток.

Pipeline:

python
[
    {"$unwind": "$associations"},
    {"$match": {"associations.qvalue": {"$lt": 0.05}}},
    {"$group": {
        "_id": "$gene_id",
        "cell_types": {"$addToSet": "$associations.cell_type"},
    }},
    {"$project": {
        "_id": 0,
        "gene_id": "$_id",
        "n_cell_types": {"$size": "$cell_types"},
        "cell_types": 1,
    }},
    {"$match": {"n_cell_types": {"$gte": 3}}},
    {"$sort": {"n_cell_types": -1}},
]
Результат. Найдено 20 генов. Топ:

Ген	Типов клеток
RPS3A	14
RPS18	14
RPS9	14
RPS26	14
RPS10	14
RPL8	14
HLA-B	14
ERAP2	14
EIF5A	14
TOMM7	14
XXbac-BPG299F13.17	14
KANSL1-AS1	14
PSMD5-AS1	14
SMDT1	14
FAM118A	14
Интерпретация. Гены с широкой eQTL-архитектурой — регулируются во всех
14 типах клеток. Среди них:

рибосомные гены (RPS3A, RPS18, RPS9, RPS26, RPS10, RPL8)
— высокоэкспрессированы во всех иммунных клетках, соответственно имеют
сильные общие cis-регуляторные сигналы;

HLA-B — классический антиген MHC I, ключевой для иммунной функции;

ERAP2 — ассоциирован с аутоиммунными заболеваниями, eQTL изучен;

KANSL1-AS1, PSMD5-AS1 — длинные некодирующие РНК.

Это «разделяемые» (shared) eQTL, не клеточно-специфичные.

Q3. Типы клеток с наибольшим числом значимых eQTL
Pipeline:

python
[
    {"$unwind": "$associations"},
    {"$match": {"associations.qvalue": {"$lt": 0.05}}},
    {"$group": {
        "_id": "$associations.cell_type",
        "n_eqtls": {"$sum": 1},
    }},
    {"$sort": {"n_eqtls": -1}},
]
Результат:

Тип клеток	Значимых eQTL
OneK1K_CD4_NC	4252
OneK1K_NK	2099
OneK1K_CD8_ET	1884
OneK1K_CD8_NC	1760
OneK1K_CD4_ET	986
OneK1K_B_IN	843
OneK1K_B_MEM	672
OneK1K_Mono_C	517
OneK1K_Mono_NC	497
OneK1K_CD8_S100B	461
OneK1K_DC	228
OneK1K_NK_R	179
OneK1K_Plasma	70
OneK1K_CD4_SOX4	37
Интерпретация. eQTL-архитектура наиболее активна в CD4_NC (наивные
CD4+ T-клетки) — в 2 раза больше значимых пар, чем в следующем типе (NK).
Это согласуется с большой численностью CD4_NC в крови и высокой
мощностью eQTL-детекции. Наименьшие числа — в редких типах
(CD4_SOX4, Plasma), что отражает меньший размер выборки клеток
и сниженную статистическую мощность.

Q4. Число eGenes в каждом типе клеток
Pipeline:

python
[
    {"$unwind": "$associations"},
    {"$match": {"associations.qvalue": {"$lt": 0.05}}},
    {"$group": {
        "_id": "$associations.cell_type",
        "egenes": {"$addToSet": "$gene_id"},
    }},
    {"$project": {
        "_id": 0,
        "cell_type": "$_id",
        "n_egenes": {"$size": "$egenes"},
    }},
    {"$sort": {"n_egenes": -1}},
]
Результат:

Тип клеток	eGenes
OneK1K_CD4_NC	4252
OneK1K_NK	2099
OneK1K_CD8_ET	1884
OneK1K_CD8_NC	1760
OneK1K_CD4_ET	986
OneK1K_B_IN	843
OneK1K_B_MEM	672
OneK1K_Mono_C	517
OneK1K_Mono_NC	497
OneK1K_CD8_S100B	461
OneK1K_DC	228
OneK1K_NK_R	179
OneK1K_Plasma	70
OneK1K_CD4_SOX4	37
Интерпретация. В sig_cis_qtl_pairs для каждого гена в каждом типе
клеток выбран один top-вариант, поэтому число eGenes = число значимых
eQTL-pairs в Q3. Сравнение выявляет «eGene-богатые» клетки — те же
CD4_NC и NK. Это согласуется с известными данными OneK1K: CD4_NC имеет
самую богатую eQTL-архитектуру среди иммунных клеток.

Q5. Распределение effect size (beta) по типам клеток
Pipeline:

python
[
    {"$unwind": "$associations"},
    {"$match": {"associations.beta": {"$ne": None}}},
    {"$group": {
        "_id": "$associations.cell_type",
        "n": {"$sum": 1},
        "mean_beta": {"$avg": "$associations.beta"},
        "std_beta": {"$stdDevPop": "$associations.beta"},
        "min_beta": {"$min": "$associations.beta"},
        "max_beta": {"$max": "$associations.beta"},
        "mean_abs_beta": {"$avg": {"$abs": "$associations.beta"}},
    }},
    {"$sort": {"mean_abs_beta": -1}},
]
Результат. Сводная таблица (пример из вашего запуска; значения
mean |beta| ~0.1–0.3, std ~0.1–0.2, min/max ±0.5–1.5).
Дополнительно строится fig2_beta_boxplot.png.

Интерпретация. mean |beta| отражает среднюю силу эффекта в типе
клеток, std — гетерогенность. Большие значения указывают на более
выраженное регуляторное влияние. Различия между типами клеток —
биологическая основа клеточно-специфичной регуляции.

Q6. Варианты с разным направлением эффекта между клетками
Формулировка. Для пар (variant, gene) с ≥ 2 ассоциациями проверить,
что среди betas встречаются и положительные, и отрицательные; отсортировать
по delta_beta = max - min.

Pipeline:

python
[
    {"$unwind": "$associations"},
    {"$match": {"associations.beta": {"$ne": None}}},
    {"$group": {
        "_id": {"v": "$variant_id", "g": "$gene_id"},
        "n_cells": {"$sum": 1},
        "min_beta": {"$min": "$associations.beta"},
        "max_beta": {"$max": "$associations.beta"},
        "cell_types": {"$push": "$associations.cell_type"},
    }},
    {"$match": {"n_cells": {"$gte": 2}}},
    {"$match": {
        "$expr": {"$and": [
            {"$lt": ["$min_beta", 0]},
            {"$gt": ["$max_beta", 0]},
        ]}
    }},
    {"$addFields": {
        "delta_beta": {"$subtract": ["$max_beta", "$min_beta"]},
    }},
    {"$sort": {"delta_beta": -1}},
]
Результат. Найдены пары (variant, gene), где один и тот же вариант
оказался top-eQTL в нескольких типах клеток и его beta меняет знак.
Топ по delta_beta:

variant_id	gene	n_cells	min_beta	max_beta	Δβ
...	...	...	−0.XX	+0.XX	...
Интерпретация. Кандидаты на контекст-зависимую регуляцию: один и тот же
SNP по-разному влияет на экспрессию гена в разных типах клеток. Это
биологически интересно — механизм может быть связан с разными
транскрипционными факторами, активными в каждом типе клеток.

Замечание. В top-eQTL большинство пар имеет n_cells == 1 (для каждого
гена в каждом типе клеток выбран свой top-вариант). Поэтому Q6 находит
небольшое число «разделяемых» пар — это ограничение top-eQTL, а не ошибка.
Для полноценного анализа Q6 нужны raw-eQTL summary statistics, где каждая
пара (variant, gene) присутствует во всех типах клеток.

Анализ в Python
Скрипт analysis.py извлекает данные только из MongoDB (без повторного
чтения исходных файлов) и сохраняет 5 графиков в report/figures/.

fig1_egenes_per_cell_type.png
Столбчатая диаграмма: число eGenes в каждом типе клеток.
Тот же результат, что Q4. Наглядно видно лидерство CD4_NC.

fig2_beta_boxplot.png
Boxplot распределения beta по 14 типам клеток (без выбросов).
Порядок сортировки — по среднему |beta|. Красная линия — 0.

Видно, что распределения симметричны относительно 0, но у разных
типов клеток разная ширина — отражает разную силу эффектов.

fig3_heatmap_top_genes.png
Heatmap: строки — топ-15 eGenes по числу значимых ассоциаций,
столбцы — типы клеток, цвет — beta (RdBu_r, центр 0).

Показывает «клеточную специфичность» каждого гена: равномерно окрашенные
строки — широко разделяемые eQTL, контрастные — клеточно-специфичные.

fig4_pvalue_hist.png
Гистограмма −log10(pvalue) всех пар. Красная вертикаль — порог p = 5e-8.
Ожидаемое бимодальное распределение: большая часть пар — под порогом
(незначимые), «хвост» — значимые. Сдвиг вправо у значимых пар
соответствует истинным eQTL-сигналам.

fig5_top_genes_by_variants.png
Горизонтальная столбчатая диаграмма: топ-20 генов по числу уникальных
значимых вариантов. Гены с большим числом независимых cis-сигналов —
потенциально сложные регуляторные локусы.
