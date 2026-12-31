# PathOlogist 2026.19

PathOlogist analyzes RNA-seq data at the level of genes and pathways. It starts from raw counts of human, mouse or rat samples. For genes it gives sample QC, differential expression and GSEA. For pathways it calculates how active and how consistent each pathway is in each sample, following Greenblum et al. 2011 [1].

This package has everything: the Python version, the MATLAB version, all pathway databases, the documents and examples. Both versions have the same window and give the same results, so you need only one of them. R is not needed.

## Start

Unzip the package completely, keep all folders together, and use one start file:

| Version | Computer | What to do |
|---|---|---|
| Python | Windows | double-click `Start_Python_Windows.bat` |
| Python | macOS, Linux | in a terminal in this folder: `sh start_python_mac_linux.sh` |
| MATLAB | Windows, macOS, Linux | open `start_matlab.m` in MATLAB and press **Run** |

The first start of the Python version installs its packages into `python/venv`. This takes a few minutes and needs the internet.

**Python, before the first start.** You need Python 3.10 to 3.15 (64-bit).

* Windows: install the Python install manager from https://www.python.org/downloads/windows/, open the Command Prompt and type `py install 3.14`.
* macOS: type `python3 --version` in the Terminal. If it is below 3.10, install Python from https://www.python.org/downloads/macos/.
* Ubuntu, Debian: `sudo apt install python3 python3-venv libxcb-cursor0 libegl1 libxkbcommon-x11-0`
* Fedora: `sudo dnf install python3 xcb-util-cursor mesa-libEGL libxkbcommon-x11`

**MATLAB, before the first start.** You need MATLAB R2014b or later with the Statistics and Machine Learning Toolbox. The Parallel Computing Toolbox is optional. Instead of pressing **Run** you can type, with your own path:

```
run('C:\PathOlogist\start_matlab.m')              % Windows
run('/Users/yourname/PathOlogist/start_matlab.m')  % macOS
run('/home/yourname/PathOlogist/start_matlab.m')   % Linux
```

Section 2 of `docs/PathOlogist_user_manual.docx` shows every step for each system, and what to do if the program does not start.

## Use it without the window

```
cd python
python -m pathologist run --counts ../examples/simulated_counts.txt \
    --samples ../examples/simulated_metadata.csv --condition Arm \
    --group1 treated --group2 control --deg --gsea --tests class \
    --save deg=treated_against_control scatter_deg gsea activity consistency \
           activity_result consistency_result --out results
```

`python` must be the Python with the packages, for example `venv/bin/python` on macOS and Linux or `venv\Scripts\python` on Windows. `python -m pathologist run --help` lists all options. The scripts `examples/run_example.py` and `examples/run_example.m` run the whole example. `examples/cluster_job_python.sh` and `examples/cluster_job_matlab.sh` are templates for a cluster.

## Criteria for the up/down states

A gene gets the states "down" and "up" if two gamma distributions fit better than one, if each holds at least **10%** of the samples, and if they overlap by at most **0.50**. Otherwise all samples of the gene get one state, which is "up" if the mean of the gene is at least **1.00** log2-CPM (2 counts per million). Samples without reads always count as 0.

The size can be a percentage or a number of samples. If it is below 3 samples, the program shows a warning and does not calculate the states. With 10%, this happens in studies with fewer than 30 samples; enter 3 samples or a higher percentage there.

The three values can be changed on the page Gene up/down states or with `--state-size`, `--max-overlap` and `--single-cutoff`. Start with the default values and check genes whose state you know. A smaller size, such as 3 samples, also finds small groups but makes more mistakes. A smaller overlap, such as 0.30, accepts only clearly separated groups. A higher cut-off, such as 2, calls fewer weakly expressed genes "up". Section 7.2 of the user manual has a short guide.

## Content

| Folder | Content |
|---|---|
| `docs` | user manual, description of the methods, pathway databases, function list |
| `python` | Python version, with tests: `python -m unittest tests.test_pathologist` |
| `matlab` | MATLAB version |
| `data` | `pathway_database.txt`, one file with all pathway databases, and the gene tables of human, mouse and rat; used by both versions |
| `examples` | simulated counts, metadata, gene annotation files, scripts |
| `pathway_files` | the four databases in BioPAX Level 3 format |

A step-by-step tutorial with a study of four conditions is a separate download, `PathOlogist_tutorial.zip`. It contains this program as well.

## Estimated run times

| Step (Python) | 12,000 genes, 46 samples | 20,000 genes, 200 samples |
|---|---:|---:|
| Load, normalize, sample QC, differential expression test | 2 s | 5 s |
| GSEA | 15 s | 15 s |
| Up/down states | 35 s | 5 min |
| Pathway scores and tests | 3 s | 4 s |

Measured on 2 cores of a 2.3 GHz server processor. We could measure the MATLAB code only in GNU Octave 8.4 on one core, where the example with 4,000 genes and 60 samples took about 8 minutes.

## Please note

* The start files were tested on Linux, but not on Windows or macOS. The MATLAB code was tested in GNU Octave 8.4, not in MATLAB itself. Please run the example first and compare the numbers with Section 3 of the user manual.
* KEGG asks for a license for some uses. To work without KEGG, choose the database without it.
* The built-in Reactome release is 96; the newest is 99 (16 December 2026). Update it on the page Pathway databases.

## Reference

1. Greenblum SI, Efroni S, Schaefer CF, Buetow KH. The PathOlogist: an automated tool for pathway-centric analysis. BMC Bioinformatics. 2011;12:133. https://doi.org/10.1186/1471-2105-12-133
