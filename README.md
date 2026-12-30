# PathOlogist tutorial

This folder shows how to analyze RNA-seq data on the level of genes and pathways with PathOlogist 2026.19. The tutorial starts from a table of raw counts and ends with the pathways that are active or inactive in each condition. All steps can be done in a window, so you do not need to write code.

The program is included in the folder `PathOlogist`, so this package is all you need.

**[Open the tutorial](01_PathOlogist_tutorial.md)**

<p align="center">
  <img src="figures/pathway_summary.png" alt="Activity and consistency of three pathways in four conditions" width="85%">
</p>

The example data are simulated. They contain 12,000 genes and 46 samples in four conditions (normoxia, mild hypoxia, severe hypoxia, reoxygenation).

| Section | Content |
|---|---|
| 1–2 | What PathOlogist does, where it comes from, the example study and its hypotheses |
| 3 | Installation on Windows, macOS, Linux, a cluster, or in MATLAB |
| 4 | Input files |
| 5 | Gene analysis: normalization, gene filter, sample QC, differential expression test, GSEA |
| 6 | Pathway analysis: up/down states, activity and consistency, network, tests, survival |
| 7 | Answers to the hypotheses, batch correction |
| 8 | Scripts for Python, MATLAB, the command line and a cluster |
| 9–11 | Limits, all tools and data sources with versions and links, how to cite |

## Quick start

You need Python 3.10 to 3.15 (64-bit), or MATLAB with the Statistics and Machine Learning Toolbox. R is not needed. If this is your first time, please follow [Section 3](01_PathOlogist_tutorial.md#3-installation-and-start) of the tutorial.

1. Open the folder `PathOlogist` and start the program with the file for your computer:

| Version | Windows | macOS, Linux |
|---|---|---|
| Python | double-click `Start_Python_Windows.bat` | `sh start_python_mac_linux.sh` |
| MATLAB | open `start_matlab.m` in MATLAB and press **Run** | the same |

2. Load `data/counts.txt` and `data/metadata.csv` and follow the tutorial.
3. Or run the whole tutorial with a script, after the first start of the Python version:

```bash
PathOlogist/python/venv/bin/python scripts/run_tutorial.py            # macOS, Linux
PathOlogist\python\venv\Scripts\python scripts\run_tutorial.py       # Windows
```

## Files

```
01_PathOlogist_tutorial.md   the tutorial
data/                        counts, metadata, list of the built-in changes
scripts/                     the tutorial as Python, shell and MATLAB scripts, and a job script for a cluster
results/                     result tables, one folder per comparison
figures/                     figures
PathOlogist/                 the program for Python and MATLAB with its databases and documents
```

## Criteria for the up/down states

All results here were made with the default criteria of version 2026.19. A gene has two states if two gamma distributions fit better than one, if each holds at least 10% of the samples, and if they overlap by at most 0.50. A gene with one state is "up" from a mean of 1.00 log2-CPM (2 counts per million). [Step 7](01_PathOlogist_tutorial.md#step-7-up-or-down) shows how to choose other values for your own data.

## Citation

1. Greenblum SI, Efroni S, Schaefer CF, Buetow KH. The PathOlogist: an automated tool for pathway-centric analysis. BMC Bioinformatics. 2011;12:133. [doi:10.1186/1471-2105-12-133](https://doi.org/10.1186/1471-2105-12-133)
2. Efroni S, Schaefer CF, Buetow KH. Identification of key processes underlying cancer phenotypes using biologic pathway analysis. PLoS One. 2007;2(5):e425. [doi:10.1371/journal.pone.0000425](https://doi.org/10.1371/journal.pone.0000425)
