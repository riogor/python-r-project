# R: анализ POSEIDON

## Docker на Linux

Достаточно Docker и Bash. Из корня репозитория запусти проверку на
синтетических данных. Она собирает образ Ubuntu 24.04 с R и пакетами
из [r2u](https://github.com/eddelbuettel/r2u) и выполняет все этапы без `poseidon.csv`.

```bash
bash r/docker.sh --test
```

Для полного анализа положи `poseidon.csv` в корень репозитория и выполни

```bash
bash r/docker.sh
```

Для отдельных этапов передай их имена, например `bash r/docker.sh ml dbscan`.
Каждый запуск с графиками перезаписывает `results/r/all_plots.pdf`.
Чтобы сохранить полный отчёт, для отдельного запуска укажи другую папку
через `POSEIDON_RESULTS`, например `POSEIDON_RESULTS=results/ml bash r/docker.sh ml`.

Скрипт монтирует исходный CSV и необязательный `POSEIDON_ML_SPLIT` только
для чтения. Можно передать путь к каталогу событий через `POSEIDON_CSV`.
PDF, PNG и CSV остаются на хосте в `results/r/`. Контейнер запускается с
UID и GID текущего пользователя. Docker кеширует зависимости между запусками.

## Запуск с локальным R

Из корня репозитория (где находится `poseidon.csv`):

```bash
Rscript r/install_packages.R
Rscript r/run_all.R
```

Для `sf` на CachyOS/Arch нужны системные библиотеки GDAL, GEOS, PROJ, UDUNITS
([инструкция установки](https://github.com/r-spatial/sf#linux)).

Можно запускать только отдельные этапы:

```bash
Rscript r/run_all.R eda gr omori
Rscript r/run_all.R ml
Rscript r/run_all.R dbscan forecast
```

Другой путь к датасету или результатам:

```bash
POSEIDON_CSV=/path/to/poseidon.csv POSEIDON_RESULTS=results/r-run2 Rscript r/run_all.R
```

Для работы в R-консоли VS Code:

```r
source("r/common.R")
source("r/01_preprocessing.R")
source("r/03_gutenberg_richter.R")
df <- preprocess_catalog(load_catalog())
run_gr(df)
save_pdf(pdf_plots, "all_plots")
```

## Скрипты

| Файл | Что делает |
|---|---|
| `01_preprocessing.R` | Загрузка и очистка данных |
| `02_eda.R` | Графики распределений, пропусков и карты (без CSV) |
| `03_gutenberg_richter.R` | Mc, b-value, сравнение регионов |
| `04_omori_utsu.R` | Анализ событий после Тохоку и Суматры |
| `05_classification.R` | Logistic Regression, Random Forest, XGBoost |
| `06_clustering.R` | DBSCAN 2D/3D в Японии и Чили |
| `07_benchmark.R` | Время выполнения |
| `08_monthly_forecast.R` | Дополнительный прогноз числа событий за месяц |

CSV и отдельные PNG сохраняются в `results/r/` (EDA сохраняет только графики).
Дополнительно `run_all.R` создаёт **один общий `results/r/all_plots.pdf`**:
каждый график EDA, Gutenberg–Richter, Омори–Уцу, классификации, DBSCAN и прогноза
занимает отдельную страницу. При выборе отдельных этапов PDF содержит графики
только этих этапов. При следующем запуске общий PDF перезаписывается.
Он создаётся через `cairo_pdf()` размером 10 × 7 дюймов.
В интерактивной R-консоли `run_eda(df)` также показывает графики.
В Git CSV и результаты не коммитятся.

`save_plot()` сохраняет PNG и добавляет график в список `pdf_plots`.
В интерактивной сессии после нужных этапов сохраните общий PDF один раз:

```r
source("r/02_eda.R")
run_eda(df)
run_gr(df)
save_pdf(pdf_plots, "all_plots")
```

Список начинается заново при `source("r/common.R")`; повторный график с тем же
именем заменяет соответствующую страницу. Путь к PDF учитывает `POSEIDON_RESULTS`.
Отдельные PNG сохраняют размеры, указанные в `save_plot()`.

## Правила для сравнения с Python

- **Очистка:** сохраняем исходный id; NA удаляем только для конкретной задачи.
  Не преобразуем дробные секунды и координатные бины в целые. Дубликаты
  проверяем; в ML и DBSCAN берём первую запись на id.
- **Gutenberg–Richter:** по регионам из `common.R` и отдельно по mag_type.
  Шаг магнитуды 0.1, Mc — максимум ненакопленной гистограммы (MAXC).
  b-value — MLE с поправкой на половину бина. Пороги min, Mc, Mc + 0.2.
  Не менее 100 событий; MAXC — приблизительная оценка.
- **Омори–Уцу:** основной толчок M ≥ 8 в заданную дату, радиусы 500 и 1200 км,
  90 дней, M ≥ 4.5, самая частая шкала магнитуд в каждой последовательности.
  Считаем события по дням, включая нулевые дни, и подгоняем
  K/(t+c)^p методом максимального правдоподобия (Poisson), исключив первый день.
  Это выборка кандидатов в афтершоки, не полноценная декластеризация.
- **ML:** earthquake против quarry blast, explosion, mining explosion.
  Используем магнитуду, глубину, координаты, год, циклические час UTC и день недели.
  `type`, `id`, `net`, `sig`, `tsunami` и параметры сети не являются признаками.
  Стратифицированный split 80/20, затем undersampling только train (до 5:1),
  seed 42. Тест не балансируем; порог 0.5, положительный класс explosion.
  Метрики включают ROC-AUC, PR-AUC и Average Precision (сопоставима с
  sklearn average_precision_score). После undersampling scores не калиброваны.
  Важность: коэффициенты LR на стандартизованных данных, impurity RF, gain XGB.
  Случайный тест не проверяет перенос на другие периоды/регионы.
  Для сравнения использовать `ml_split.csv` (id, partition);
  можно передать этот файл через `POSEIDON_ML_SPLIT`.
- **DBSCAN:** одна и та же выборка до 20 000 событий в каждом регионе, seed 42.
  Локальная равноудалённая проекция WGS84; x, y и глубина в км.
  eps = 25 км, minPts = 10, также eps ±25%. Шум в R — 0, в sklearn — -1.
  Сравнивать одинаковые id и координаты из `dbscan_assignments.csv`, не номера
  кластеров. Выборка влияет на плотность кластеров.
- **Прогноз:** последние 12 полных месяцев — тест, одношаговый прогноз
  числа зарегистрированных событий. Baseline по lag1, lag12, историческому
  среднему и линейной регрессии. Метрики MAE/RMSE.
- **Время:** `benchmark.csv` содержит время этапов вместе с экспортом.
  Общий PDF записывается в конце и учитывается отдельным этапом `pdf`.
  В ML и DBSCAN отдельно записываем время обучения. Итоговые замеры делать
  несколько раз на одном компьютере с одинаковыми параметрами и числом потоков.

## Тестирование

Для проверки количества страниц нужен пакет `qpdf` (только для тестов):

```bash
Rscript -e 'install.packages("qpdf", repos = "https://cloud.r-project.org")'
Rscript r/smoke_test.R
```

GitHub Actions запускает этот тест на маленьком синтетическом каталоге,
а не на полном POSEIDON. Тест проверяет, что создан только один непустой PDF
с корректной сигнатурой и по одной странице на каждый PNG, а `save_pdf()`
закрывает графическое устройство даже при ошибке печати.

Источники: [USGS ComCat](https://earthquake.usgs.gov/data/comcat/data-eventterms.php),
[Ogata & Yamashina (1986)](https://doi.org/10.4294/jpe1952.34.187),
[Woessner & Wiemer (2005)](https://doi.org/10.1785/0120040007),
[Utsu et al. (1995)](https://doi.org/10.4294/jpe1952.43.1).
