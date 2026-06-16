# ecg-fda-tda-analysis
Functional and Topological Analysis of ECG Heartbeat Signals using the MIT-BIH Arrhythmia Database.
# ECG Functional Data Analysis and Topological Data Analysis

## Project Description

This project applies Functional Data Analysis (FDA) and Topological Data Analysis (TDA) to ECG heartbeat signals from the MIT-BIH Arrhythmia Database.

The analysis includes ECG data preprocessing, B-spline smoothing, functional representation of ECG beats, and persistent homology analysis.

## Dataset

The project uses a balanced ECG beat dataset extracted from MIT-BIH Arrhythmia Database records.

The full dataset is not uploaded to this GitHub repository because the file size is too large for normal GitHub upload.

A small sample dataset is included in:

```text
data/sample/sample_ecg_beats.csv
```

For the full analysis, the complete dataset should be placed locally in:

```text
data/raw/balanced_ecg_beats.csv
```

The `data/raw/` folder is ignored using `.gitignore`.

## Repository Structure

```text
scripts/            Code used for ECG preprocessing, FDA, and TDA analysis
data/sample/        Small sample ECG dataset
outputs/figures/    Figures generated from the analysis
report/             Final project report
README.md           Project documentation
.gitignore          Files and folders ignored by Git
LICENSE             Project license
```

## Methodology

The project workflow includes:

1. Loading and preprocessing ECG heartbeat data.
2. Creating a balanced ECG beat dataset.
3. Applying B-spline smoothing.
4. Representing ECG signals as functional data.
5. Performing Functional Data Analysis.
6. Applying Topological Data Analysis using persistent homology.
7. Generating figures and interpreting results.

## Main Files

The main analysis files are available in the `scripts/` folder.

The final project report is available in the `report/` folder.

The generated plots are available in the `outputs/figures/` folder.

## Required R Packages

The project uses R and the following packages:

```r
tidyverse
ggplot2
fda
TDA
dplyr
readr
pracma
```

Install the required packages in R using:

```r
install.packages(c("tidyverse", "ggplot2", "fda", "TDA", "dplyr", "readr", "pracma"))
```

## How to Run the Project

1. Download or clone this repository.
2. Open the R script from the `scripts/` folder.
3. If the full dataset is available, place it in:

```text
data/raw/balanced_ecg_beats.csv
```

4. If the full dataset is not available, the script can use the sample dataset from:

```text
data/sample/sample_ecg_beats.csv
```

5. Run the analysis script in RStudio.

## Notes

The full ECG dataset is not included because of GitHub file-size limitations. Only a small sample dataset is provided for demonstration.

## Author
Lakshmi Umesh 
## License

This project is licensed under the MIT License.
