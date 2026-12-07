# R Models Analysis

A research workspace of **R, R Markdown and Python** analyses covering statistical modelling, epidemiology, public-health surveys, spatial mapping and antimicrobial resistance (AMR) surveillance, with a focus on Kenya.

[![R syntax check](https://github.com/bonsoul/R.Models_Analysis/actions/workflows/r.yml/badge.svg)](https://github.com/bonsoul/R.Models_Analysis/actions/workflows/r.yml)

> [!NOTE]
> This repository is a collection of working analyses, not an installable R or Python package. Scripts may depend on local datasets, specific package versions and relative paths. Run each script from the repository root and read its header first.

---

## Contents

- [Highlights](#highlights)
- [Repository structure](#repository-structure)
- [Getting started](#getting-started)
- [Example workflows](#example-workflows)
- [Testing and validation](#testing-and-validation)
- [Data handling and ethics](#data-handling-and-ethics)
- [Reproducibility standards](#reproducibility-standards)
- [Contributing](#contributing)

---

## Highlights

| Theme | What it covers |
|---|---|
| **AMR surveillance** | Resistance summaries, pathogen distribution, SIR categories, AWaRe classification, culture-result availability, antibiotic prescribing against the Kenya Essential Medicines List (KEML), public vs private sector use, and environmental surveillance of the Nairobi River Basin |
| **Epidemiology and forecasting** | Disease trends, case forecasts, mortality and case-fatality rates, geographic burden. The cholera example (Kenya, 2008–2023) combines descriptive epidemiology, mixed-effects mortality models and incidence forecasting |
| **Statistical methods** | ANOVA, chi-square tests, correlation matrices, regression, classification and survival modelling |
| **Survey research** | Adherence, depression (PHQ), healthcare knowledge, HIV, RVF KAP (Wajir), hepatitis B and related questionnaire analyses, with publication-ready tables |
| **Spatial analysis** | County and subcounty maps of Kenya built from shapefiles and GeoJSON |
| **Teaching examples** | Regression modelling, cholera forecasting and a tips-dataset pipeline in Python |

---

## Repository structure

### Code

| Path | Description |
|---|---|
| `R Scripts/` | Main collection of R scripts, R Markdown reports and Python scripts |
| `AMR Visuals/` | Scripts and charts for AMR surveillance visualisation |
| `Chorela_Modelling/` | Cholera cleaning and modelling example (`cleaned_cholera_data.csv`, `modelling_script.R`) |
| `tests/` | Automated tests for the Python pipeline |
| `.github/workflows/` | Continuous integration (Python pipeline and R syntax checks) |

### Data

| Path | Description |
|---|---|
| `Datasets/` | Survey datasets and supporting inputs |
| `Hepatitis B Report/` | Hepatitis B datasets and report documents |
| `tables/` | CSV datasets and exported tables |
| `shapefiles/`, `Africa Shape/` | Spatial boundary files |

### Outputs

| Path | Description |
|---|---|
| `Images/`, `figures/` | Charts and other image outputs |
| `outputs/` | Exported report figures and analysis outputs |
| `amr_outputs/`, `01amr_outputs/`, `amr_outputs1/`, `amr_outputs2/` | AMR analysis outputs |
| `DOCX/` | Word documents and formatted tables |

### Project files

| Path | Description |
|---|---|
| `requirements.txt` | Python dependencies |
| `r-modeling-benchpress.Rproj` | RStudio project file |

---

## Getting started

### Prerequisites

- **R** (4.x recommended) with RStudio
- **Python** 3.9 or later, for the Python pipeline only

### R setup

1. Open `r-modeling-benchpress.Rproj` in RStudio, or set the repository root as your working directory.
2. Install the packages a script needs. Package lists vary by script, and the `library()` calls at the top show which. For example:

   ```r
   install.packages(c("tidyverse", "rmarkdown"))
   ```

3. Render an R Markdown report:

   ```r
   rmarkdown::render(file.path("R Scripts", "NotebookName.Rmd"))
   ```

### Python setup

The Python components cover the tips-dataset cleaning, visualisation and linear-regression example.

**Windows (PowerShell)**

```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

**macOS / Linux**

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

---

## Example workflows

### Tips-dataset pipeline (Python)

Run the three steps in order from the repository root:

```bash
python "R Scripts/01_clean.py"
python "R Scripts/02_visualize.py"
python "R Scripts/03_model.py"
```

The pipeline reads `tables/tips.csv` and creates:

- `tables/tips_clean.csv` — cleaned records and the `tip_pct` field
- `Images/tip_drivers_barchart.png` — standardised regression coefficients
- `outputs/model_results.txt` — test-set metrics and baseline comparison

These generated files are ignored by Git.

## R setup

Open `r-modeling-benchpress.Rproj` in RStudio, or set the repository directory
as the R working directory.

Install package dependencies required by a specific script before running it.
For example:

```r
install.packages(c("tidyverse", "rmarkdown"))
```

Render an R Markdown report with:

```r
rmarkdown::render(file.path("R Scripts", "NotebookName.Rmd"))
```

Paths and package requirements vary between scripts. Check the top of a script
before execution and keep the working directory at the repository root.

## Data and generated files

- Treat files in `Datasets/` and other source folders as inputs.
- Keep raw and sensitive data outside version control.
- Review generated charts, tables, and `.html` reports before publication.
- Do not upload confidential, identifiable, or participant-level records.
- Where possible, preserve an audit trail between source data, script, output,
  and report.

## Testing and validation

Run the automated Python test:

```bash
python -m unittest discover -s tests -p "test_*.py"
```

GitHub Actions validates the Python pipeline and parses every R script for syntax errors on each push. Syntax checks confirm that scripts parse. They do not confirm that analyses run end to end, because many depend on local data.

---

## Data handling and ethics

- Treat `Datasets/` and other source folders as **read-only inputs**.
- Keep raw and sensitive data outside version control.
- **Never upload confidential, identifiable or participant-level records.**
- Review generated charts, tables and `.html` reports before publication.
- Keep an audit trail linking source data, script, output and report.

---
