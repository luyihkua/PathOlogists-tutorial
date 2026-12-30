# PathOlogist tutorial: from raw RNA-seq counts to pathway activity and consistency

<details open>
<summary><b>Contents</b></summary>

- [1. What is PathOlogist?](#1-what-is-pathologist)
- [2. The example study](#2-the-example-study)
- [3. Installation and start](#3-installation-and-start)
  - [3.1 Download](#31-download)
  - [3.2 Python on Windows](#32-python-on-windows)
  - [3.3 Python on macOS](#33-python-on-macos)
  - [3.4 Python on Linux](#34-python-on-linux)
  - [3.5 MATLAB on Windows, macOS and Linux](#35-matlab-on-windows-macos-and-linux)
  - [3.6 Python for the scripts of this tutorial](#36-python-for-the-scripts-of-this-tutorial)
  - [3.7 Check](#37-check)
- [4. Input files](#4-input-files)
- [5. Gene analysis](#5-gene-analysis)
  - [Step 1. Load the data](#step-1-load-the-data)
  - [Step 2. Normalize, filter, transform](#step-2-normalize-filter-transform)
  - [Step 3. Check the samples](#step-3-check-the-samples)
  - [Step 4. Run the differential expression test](#step-4-run-the-differential-expression-test)
  - [Step 5. Run the GSEA](#step-5-run-the-gsea)
  - [Step 6. Save the results](#step-6-save-the-results)
- [6. Pathway analysis](#6-pathway-analysis)
  - [Step 7. Up or down?](#step-7-up-or-down)
  - [Step 8. Activity and consistency](#step-8-activity-and-consistency)
  - [Step 9. Look inside a pathway](#step-9-look-inside-a-pathway)
  - [Step 10. Test the pathways](#step-10-test-the-pathways)
  - [Step 11. Heatmap, correlation and survival](#step-11-heatmap-correlation-and-survival)
- [7. Did we answer our questions?](#7-did-we-answer-our-questions)
  - [Optional: correct a batch effect](#optional-correct-a-batch-effect)
- [8. Run everything with a script](#8-run-everything-with-a-script)
  - [How parallel processing speeds up the analysis](#how-parallel-processing-speeds-up-the-analysis)
- [9. Limits](#9-limits)
- [10. Tools and sources](#10-tools-and-sources)
  - [10.1 Software to install](#101-software-to-install)
  - [10.2 Methods inside the program](#102-methods-inside-the-program)
  - [10.3 Data](#103-data)
- [11. How to cite](#11-how-to-cite)
- [References](#references)

</details>

In this tutorial we take a table of raw RNA-seq counts with four conditions and find out which pathways are switched on or off in each condition. Every step has a button in the window of PathOlogist 2026.19, and Section 8 has the same steps as scripts. Plan 15 minutes for the installation and 45 minutes for the analysis. Most of this time is for reading and looking at the results. The calculations themselves take about 2 minutes:

| Step | Estimated time |
|---|---|
| Installation, only once | 5 to 15 minutes, depending on the internet |
| Step 1. Load the data | 2 seconds |
| Steps 2 to 4. Normalize, sample QC, differential expression test | below 1 second each |
| Step 5. GSEA | 15 seconds per comparison |
| Step 7. Up/down states | 35 seconds |
| Step 8. Activity and consistency | 2 seconds |
| Steps 9 to 11. Network, tests, heatmap, survival | about 1 second each |
| Saving the results of a page | 2 to 5 seconds |
| Batch correction (optional) | 1 second with ComBat, 5 seconds with ComBat-seq |
| The whole tutorial as a script | about 2 minutes |

We measured this with the Python version on 2 cores of a 2.3 GHz server processor. On 1 core, the GSEA and the up/down states take twice as long. With 20,000 genes and 200 samples, the up/down states take about 5 minutes and the other steps up to 15 seconds. In MATLAB, plan more time. We could only measure the code in GNU Octave, where the up/down states of 4,000 genes in 60 samples took 6 minutes.

---

# 1. What is PathOlogist?

PathOlogist analyzes RNA-seq data on the level of genes (normalization, sample quality, differential expression, GSEA) and on the level of pathways. For every pathway in every sample it calculates two scores, **activity** and **consistency** [[1](#references), [2](#references)].

The idea is that a disease or a treatment can change a whole pathway although no single gene stands out in all samples [[2](#references)]. One tumor may have lost the enzyme of a reaction, and the next one may lack its input. The reaction stops in both. PathOlogist therefore does not treat a pathway as a list of genes. It looks at each reaction and combines the inputs, enzymes, inhibitors and products.

<p align="center">
  <img src="figures/overview/interaction.png" alt="Figure 1. One interaction of a pathway" width="75%">
</p>

<p align="center"><b>Figure 1.</b> One interaction of a pathway. Each molecule has a probability p of being "up" in the sample.</p>

For one interaction [[1](#references), [2](#references)]:

- Activity = p(inputs) × p(enzymes and activators) × (1 − p(inhibitors))
- Consistency = activity × p(output) + (1 − activity) × (1 − p(output))

The score of a pathway is the mean of its interactions and lies between 0 and 1.

| | High consistency | Low consistency |
|---|---|---|
| **High activity** | The pathway can run and its products are there | The pathway should run, but its products are missing |
| **Low activity** | The pathway is off and its products are missing, too | The products are there although the pathway looks off |

Efroni, Schaefer and Buetow described the scores in 2007 [[1](#references)]. Greenblum and colleagues published PathOlogist in 2011 as a MATLAB program for microarray data, with the pathways of the Pathway Interaction Database [[2](#references), [3](#references)]. The present version uses raw RNA-seq counts and exists in Python and MATLAB. The formulas are the same. RMA normalization [[4](#references)] was replaced by TMM and voom [[5](#references), [6](#references)], a gene can now also have a single state, and Reactome was added [[7](#references)].

# 2. The example study

We simulated a hypoxia (low oxygen) experiment with 46 samples, so we know what is in the data and can check whether the program finds it. Please do not draw biological conclusions from the numbers.

| Condition | Oxygen | Samples | Names |
|---|---:|---:|---|
| `Normoxia` (control) | 21% | 12 | S01–S12 |
| `Mild_hypoxia` | 5% | 12 | S13–S24 |
| `Severe_hypoxia` | 1% | 12 | S25–S36 |
| `Reoxygenation` | 21% | 10 | S37–S46 |

We want to test three hypotheses:

| Hypothesis | Why | Built into the data |
|---|---|---|
| **H1.** Glycolysis is active only in hypoxia | HIF-1 turns on its enzymes when oxygen is low [[8](#references)] | 28 genes |
| **H2.** The HIF-1 network keeps its activity but becomes more consistent in hypoxia | HIF-1α is controlled at the protein level, so its RNA is always there, while its target genes are on only in hypoxia [[8](#references)] | 23 genes |
| **H3.** The cell cycle is off in severe hypoxia and after reoxygenation | Most cells divide less when oxygen is low [[9](#references)]; the slow recovery is our assumption | 39 genes |

The 90 genes are listed in [`data/built_in_changes.txt`](data/built_in_changes.txt). Another 400 genes have random differences, and sample `S17` has very few reads.

# 3. Installation and start

You need either Python or MATLAB. Both versions have the same pages and write the same files. R is not needed, and the pathways and gene tables are included in the program.

| | Python version | MATLAB version |
|---|---|---|
| **Needed** | Python 3.10 to 3.15, 64-bit | MATLAB R2014b or later, Statistics and Machine Learning Toolbox |
| **Installed at the first start** | numpy, scipy, matplotlib, PySide6 [[10](#references), [11](#references), [12](#references), [13](#references)] | nothing |
| **Start file on Windows** | double-click `Start_Python_Windows.bat` | open `start_matlab.m` in MATLAB, press **Run** |
| **Start file on macOS and Linux** | `sh start_python_mac_linux.sh` in a terminal | open `start_matlab.m` in MATLAB, press **Run** |

## 3.1 Download

This tutorial comes together with the program. Download `PathOlogist_tutorial.zip` from the [Releases](../../../releases) page and unzip it completely. The folder `PathOlogist` inside is the whole program, so you need no other download:

```
PathOlogist_tutorial/
├── 01_PathOlogist_tutorial.md    this tutorial
├── data/                         example data
├── scripts/                      the tutorial as scripts
├── figures/   results/           what you should get
└── PathOlogist/                  the program
    ├── Start_Python_Windows.bat  start files
    ├── start_python_mac_linux.sh
    ├── start_matlab.m
    ├── python/   matlab/         the program in both languages
    ├── data/                     pathway databases and gene tables
    ├── docs/                     user manual and other documents
    └── examples/                 small example with scripts
```

If you only want the program, download `PathOlogist.zip`. It has the same folder `PathOlogist` without the tutorial. If you have it already, you can use it for the tutorial too.

## 3.2 Python on Windows

1. If you do not have Python 3.10 or later, install the **Python install manager** from [python.org](https://www.python.org/downloads/windows/) or the Microsoft Store [[14](#references)].
2. Press the Windows key, type `cmd` and press Enter. Type `py install 3.14` and then `py --version`. You should see a version number.
3. Right-click `PathOlogist_tutorial.zip`, choose **Extract All**, and enter `C:\` as the place, so that you get the folder `C:\PathOlogist_tutorial`.
4. Open the folder `PathOlogist` in it and double-click `Start_Python_Windows.bat`. If Windows warns you, press **More info** and **Run anyway**.

The first start installs the packages in a black window and takes a few minutes. Then the program opens. Later, double-click the same file again. Leave the black window open while you work.

## 3.3 Python on macOS

1. Open the **Terminal** (Command and space bar, then type `Terminal`) and type `python3 --version`. If the number is below 3.10, or if macOS offers to install developer tools, press **Cancel**, install [Python from python.org](https://www.python.org/downloads/macos/), and open a new Terminal window.
2. Double-click `PathOlogist_tutorial.zip` and move the folder `PathOlogist_tutorial` to your home folder.
3. Type these lines in the Terminal, now and at every later start:

```bash
cd ~/PathOlogist_tutorial/PathOlogist
sh start_python_mac_linux.sh
```

## 3.4 Python on Linux

Install Python and the system packages for the window [[15](#references)]:

```bash
# Ubuntu, Debian
sudo apt install python3 python3-venv unzip libxcb-cursor0 libegl1 libxkbcommon-x11-0
# Fedora
sudo dnf install python3 unzip xcb-util-cursor mesa-libEGL libxkbcommon-x11
```

Then unzip and start. Later, only the last two lines are needed:

```bash
unzip PathOlogist_tutorial.zip
cd PathOlogist_tutorial/PathOlogist
sh start_python_mac_linux.sh
```

## 3.5 MATLAB on Windows, macOS and Linux

1. Start MATLAB and type `ver`. The list should contain "Statistics and Machine Learning Toolbox". If not, install it on the tab **Home** with **Add-Ons**.
2. On the tab **Home**, press **Open** and choose `start_matlab.m` in the folder `PathOlogist`.
3. On the tab **Editor**, press **Run**. If MATLAB asks about the folder, press **Change Folder** or **Add to Path**.

Or type one line, now and at every later start:

```matlab
run('C:\PathOlogist_tutorial\PathOlogist\start_matlab.m')              % Windows
run('/Users/yourname/PathOlogist_tutorial/PathOlogist/start_matlab.m')  % macOS
run('/home/yourname/PathOlogist_tutorial/PathOlogist/start_matlab.m')   % Linux
```

## 3.6 Python for the scripts of this tutorial

The scripts use the environment that the start file has made. Switch it on in a terminal in the folder `PathOlogist_tutorial`:

```bash
source PathOlogist/python/venv/bin/activate    # macOS, Linux
PathOlogist\python\venv\Scripts\activate       # Windows, Command Prompt
```

You can also make an environment yourself, for example with conda [[16](#references)]:

```bash
conda create -n pathologist python=3.13
conda activate pathologist
pip install -r PathOlogist/python/requirements.txt
```

On a server or cluster without a window, numpy, scipy and matplotlib are enough. Use the scripts in Section 8 there.

## 3.7 Check

The window should show **version 2026.19**. In Python, you can also run 19 small examples. Type this in the folder `PathOlogist`. The last line should end with **all equal**:

```bash
sh start_python_mac_linux.sh examples      # macOS, Linux
Start_Python_Windows.bat examples          # Windows, Command Prompt
```

| Problem | Solution |
|---|---|
| `Python was not found` (Windows) | Install the Python install manager |
| `The folder "python" was not found` | Unzip the package completely and leave the start file in the folder `PathOlogist` |
| `No matching distribution found for PySide6` | Use Python 3.10 to 3.15, 64-bit |
| `Could not load the Qt platform plugin "xcb"` (Linux) | Install the system packages of Section 3.4 |
| `No module named numpy` | Switch on the environment (Section 3.6) |
| Packages are damaged or the first start was interrupted | Delete the folder `python/venv` and start again |
| MATLAB asks for the Statistics and Machine Learning Toolbox | Install it with **Add-Ons** |

More messages are in Section 2.7 of the user manual (`PathOlogist/docs/PathOlogist_user_manual.docx`). We tested the start file for macOS and Linux on Linux only, and we had no Windows computer or Mac. The MATLAB code was run in GNU Octave but not in MATLAB itself. If something does not work, please open an issue.

# 4. Input files

**Raw counts** ([`data/counts.txt`](data/counts.txt)) have genes in rows and samples in columns, separated by tabs or commas. The gene IDs can be Ensembl IDs, symbols or NCBI Entrez Gene IDs of human, mouse or rat. TPM, FPKM, CPM and log values are refused. Tables of featureCounts, HTSeq, tximport and nf-core/rnaseq work directly.

| gene_id | gene_name | S01 | S02 | S03 | ... |
|---|---|---:|---:|---:|---|
| ENSG00000105173 | CCNE1 | 1868 | 2513 | 878 | ... |
| ENSG00000100644 | HIF1A | 3290 | 1811 | 1461 | ... |
| ENSG00000134333 | LDHA | 829 | 744 | 297 | ... |

**Sample metadata** ([`data/metadata.csv`](data/metadata.csv)) have one line per sample in any order. In the column `Censor`, **1 means censored and 0 means event**. Many other programs use it the other way round.

| sample_id | Condition | Oxygen_percent | Batch | Sex | Age | Lactate_mM | Survival | Censor |
|---|---|---|---|---|---|---|---|---|
| S05 | Normoxia | 21 | run1 | F | 66 | 1.78 | 718 | 0 |
| S45 | Reoxygenation | 21 | run1 | F | 41 | 1.31 | 417 | 0 |
| S22 | Mild_hypoxia | 5 | run2 | F | 55 | 6.44 | 247 | 0 |
| S44 | Reoxygenation | 21 | run2 | M | 56 | 3.24 | 81 | 0 |
| ... | | | | | | | | |

**Gene annotation** is added by the program: chromosome, Ensembl ID, Entrez ID, symbol and description from Ensembl [[17](#references), [18](#references)]. You can also load your own GTF file or table.

**Pathways** are included as well. We use Reactome, NCI/Nature and BioCarta (2,056 pathways). KEGG is also built in, but its terms ask for a license in some cases [[19](#references)], so we leave it out here.

# 5. Gene analysis

<p align="center">
  <img src="figures/overview/workflow.png" alt="Figure 2. The two workflows" width="58%">
</p>

<p align="center"><b>Figure 2.</b> The two workflows. Weakly expressed genes are filtered out in the gene analysis only.</p>

## Step 1. Load the data

1. Open **Input**, page **Data files** (1).
2. Choose **Reactome 96, NCI/Nature, BioCarta** as pathway annotation (2).
3. Press **Load raw counts...** (3) and select `counts.txt` in the folder `data` of the tutorial.
4. Press **Load sample metadata...** (4) and select `metadata.csv` in the same folder.
5. Check that **Condition column** (5) shows `Condition`.

The panel at the bottom of the window (7) shows what the program is doing. While a step runs, you see its name, its settings and the time it takes, and long steps have a progress bar and a **Cancel** button. If a step stops with **Not finished**, the page shows the reason in red.

<p align="center">
  <img src="figures/window/input.png" alt="Figure 3. The input page after loading" width="85%">
</p>

<p align="center"><b>Figure 3.</b> The input page after loading. The program reports 11,998 genes, 46 samples and 4 conditions.</p>

## Step 2. Normalize, filter, transform

Open **Gene analysis**, page **Normalize and transform**, and press **Normalize, filter, transform**. TMM makes the samples comparable [[5](#references)]. The filter then removes genes with a normalized count below 10 in at least as many samples as the smallest condition has (here 10), and voom transforms the counts to log2 values [[6](#references)]. A count of 0 stays 0.

After this step 9,586 genes stay and 2,412 are removed. Look at [`gene_filter.txt`](results/genes/gene_filter.txt) before you go on. *CA9*, a known HIF-1 target, is lost because it has no reads in the 22 samples with normal oxygen. To keep such genes, enter a larger number in **Left out if low in ... samples**. With 23, *CA9* stays and has the smallest p value in severe hypoxia.

## Step 3. Check the samples

Open **Sample QC** and press **Run sample QC**.

<p align="center">
  <img src="figures/genes/qc_pca.png" alt="Figure 4. PCA of the 500 most variable genes" width="88%">
</p>

<p align="center"><b>Figure 4.</b> PCA of the 500 most variable genes. The red ring marks a sample that should be checked.</p>

The four conditions form four groups. The condition explains 97% of PC1 and 95% of PC2, while sequencing run, sex and age explain almost nothing, so no batch correction is needed. `S17` is marked because it has 2.1 million reads, while the others have 14 to 28 million. It lies with its group, so we keep it. The program never removes a sample.

## Step 4. Run the differential expression test

Open **Differential expression test** and repeat these steps for each condition:

1. Choose the condition on the left (1) and `Normoxia` on the right (2).
2. Press **Run differential expression test** (3).
3. Open the tab **Table and scatter plot** (6) and click a gene, or enter its symbol (4). The scatter plot (5) shows its expression in every sample.
4. Open the tab **Heatmap** after pressing **Draw heatmap** if you want to see the best genes together.

<p align="center">
  <img src="figures/window/differential_expression_test.png" alt="Figure 5. Severe hypoxia against normoxia with the scatter plot of LDHA" width="85%">
</p>

<p align="center"><b>Figure 5.</b> Severe hypoxia against normoxia with the scatter plot of <em>LDHA</em>. The title gives the symbol with the gene ID, the log2 fold change, the p value and the adjusted p value.</p>

The test follows limma-voom [[6](#references), [20](#references), [21](#references)], and the p values are adjusted with the method of Benjamini and Hochberg [[22](#references)].

| Comparison with `Normoxia` | Higher | Lower | Examples |
|---|---:|---:|---|
| `Mild_hypoxia` | 89 | 58 | *ENO4*, *PKLR*, *LDHA*, *EPO* up |
| `Severe_hypoxia` | 94 | 85 | *PKLR*, *EPO*, *BNIP3* up; *BUB1B*, *CCNE2* down |
| `Reoxygenation` | 43 | 95 | *SKP2*, *PCNA* down |

*Adjusted p value below 0.05 and at least a twofold change. In severe hypoxia, 86 of the 90 built-in genes are found.*

The table is saved as [`deg_results.txt`](results/Severe_hypoxia_vs_Normoxia/deg_results.txt):

| `Chr` | `ensgene` | `entrez` | `symbol` | `gene_description` | `AveExp` | `log2FC` | `stats` | `p_value` | `p_adj` |
|---|---|---|---|---|---:|---:|---:|---:|---:|
| 1 | ENSG00000143627 | 5313 | PKLR | pyruvate kinase L/R | 4.34 | 4.11 | 24.2 | 4.71e-19 | 1.91e-15 |
| 21 | ENSG00000141959 | 5211 | PFKL | phosphofructokinase, liver type | 4.86 | 4.09 | 24.1 | 5.1e-19 | 1.91e-15 |
| 7 | ENSG00000130427 | 2056 | EPO | erythropoietin | 5.45 | 3.53 | 24 | 5.96e-19 | 1.91e-15 |
| 10 | ENSG00000188316 | 387712 | ENO4 | enolase 4 | 5.21 | 3.42 | 23.1 | 1.4e-18 | 2.89e-15 |
| 6 | ENSG00000170950 | 5232 | PGK2 | phosphoglycerate kinase 2 | 4.24 | 4.36 | 23.1 | 1.51e-18 | 2.89e-15 |

`AveExp` is the mean expression in log2 counts per million, `log2FC` the log2 fold change (1 means twice as high as in the control), and `stats` the moderated t statistic. Report `p_adj`. The scatter plot helps to judge a gene: *LDHA* is clearly higher in 10 of the 12 samples of severe hypoxia, but `S25` and `S28` look like normoxia. The table alone does not show this.

## Step 5. Run the GSEA

Open **Enrichment (GSEA)** and press **Run GSEA**, **Dot plot: activated** and **Dot plot: suppressed**. GSEA tests whether the genes of a pathway collect at one end of the ranked gene list [[23](#references), [24](#references)]. Pathways with 10 to 500 measured genes are tested.

| | |
|---|---|
| ![Activated pathways](figures/Severe_hypoxia_vs_Normoxia/gsea_dotplot_activated.png) | ![Suppressed pathways](figures/Severe_hypoxia_vs_Normoxia/gsea_dotplot_suppressed.png) |

<p align="center"><b>Figure 6.</b> The 20 strongest activated (left) and suppressed (right) pathways in severe hypoxia. The size of a dot is the number of core genes, and red means a small adjusted p value.</p>

| Comparison with `Normoxia` | Activated (adj. p < 0.05) | Suppressed (adj. p < 0.05) | Strongest pathway |
|---|---:|---:|---|
| `Mild_hypoxia` | 7 | 0 | HIF-1-alpha transcription factor network, NES 3.1 |
| `Severe_hypoxia` | 13 | 50 | HIF-1-alpha transcription factor network, NES 3.1 |
| `Reoxygenation` | 0 | 40 | Switching of origins to a post-replicative state, NES −2.7 |

The dot plots always show 20 pathways, even if they are not significant. Check the column `p.adjust` before you report one.

## Step 6. Save the results

Results stay in memory until you save them. In the box **Save the results of this section**:

1. Tick what you need.
2. Click a **File name** if you want another one, for example `Severe_hypoxia_vs_Normoxia` instead of `deg_results`. The ending is added by the program: `.txt` for tables (tab-delimited) and `.png` for pictures (300 dpi).
3. Enter the **Folder** or press **Choose...**, and press **Save ticked results**.

We kept the usual names and used one folder for each comparison. If a file is there already, the program asks before it is replaced. **Save project...** keeps the whole analysis in one file.

# 6. Pathway analysis

## Step 7. Up or down?

Open **Pathway analysis**, page **Gene up/down states**, and press **Calculate UDP** (1). The program now uses all 11,998 genes without the filter. It fits one gamma distribution and a mixture of two to every gene [[1](#references), [2](#references)]. Three criteria can be changed on the page, and we keep their default values:

| Criterion | Rule | Default |
|---|---|---|
| Better model | two distributions fit better than one (BIC and AIC) | fixed |
| **Each holds at least** (3) | size of each group, as a percentage of the samples with reads or as a number of samples; never fewer than 3 | **10%** (here 5 of 46 samples) |
| **Overlap at most** (2) | share of the area that the two distributions have in common; 0 is apart, 1 is the same mean | **0.50** |
| **All "up" when its mean log2-CPM is at least** (4) | for genes with one state only: all samples are "up" from this value and "down" below it | **1.00** (2 counts per million) |

A gene has two states if the first three rules hold. Otherwise all its samples get the same state.

<p align="center">
  <img src="figures/window/updown.png" alt="Figure 7. The gene LDHA has two states" width="85%">
</p>

<p align="center"><b>Figure 7.</b> The gene <em>LDHA</em> has two states. The blue curve is "down", the red curve is "up", and the dashed line is the probability of "up" (5).</p>

In our data 1,950 genes have two states. The others have one state. A sample without reads always has the probability 0.

**Warning for too few samples.** One or two samples cannot show a state. If the size is below 3 samples, the page shows a warning in red and the states are not calculated. For example, 10% of 20 samples are only 2 samples. Then enter 3 samples or at least 15%.

**How to set the criteria for your own data**

1. Start with the default values. Then look at a few genes that you know in the tab **Fit of the selected gene**: one that is on in only some samples, one that is always on, and one that is always off.
2. Lower the size to 5% or 3 samples if a small group matters to you, for example a rare subtype. Raise it to 20% if you only want states that many samples share.
3. If genes with only one visible group are divided into two states, lower the overlap to 0.30. We do not recommend values above 0.50, because the groups are then hardly apart.
4. If genes that should be off are called "up", raise the cut-off to 2 (4 counts per million). If weakly expressed genes that matter to you are called "down", lower it to 0 (1 count per million).
5. Choose the values before you look at the pathway tests, use them for all samples, and report them. They are in `run_info.txt`.

It is also good to know how much the results depend on these values. With a cut-off of 0, the mean activity of 135 of 2,302 pathways in our data changes by more than 0.1. With a size of 3 samples, only 14 change. The three pathways of our hypotheses stay the same.

## Step 8. Activity and consistency

Open **Activity and consistency** and press **Calculate metrics**.

<p align="center">
  <img src="figures/pathway_summary.png" alt="Figure 8. Activity and consistency of our three pathways" width="88%">
</p>

<p align="center"><b>Figure 8.</b> Activity and consistency of our three pathways. Every dot is a sample, and the dashed line is the cut-off of 0.5.</p>

| Pathway | Score | Normoxia | Mild hypoxia | Severe hypoxia | Reoxygenation |
|---|---|---:|---:|---:|---:|
| Glycolysis | activity | 0.39 | 0.71 | 0.70 | 0.36 |
| Glycolysis | consistency | 0.52 | 0.84 | 0.83 | 0.49 |
| HIF-1-alpha transcription factor network | activity | 0.97 | 0.98 | 0.98 | 0.97 |
| HIF-1-alpha transcription factor network | consistency | 0.38 | 0.88 | 0.88 | 0.37 |
| Cell cycle: G1/S check point | activity | 0.89 | 0.93 | 0.44 | 0.41 |
| Cell cycle: G1/S check point | consistency | 0.85 | 0.87 | 0.83 | 0.84 |

As expected, the activity of glycolysis rises in hypoxia and drops again after reoxygenation. The HIF-1 network is active everywhere, but at normal oxygen its consistency is low, because the regulator is there and the products are not. The cell cycle loses its activity in severe hypoxia and does not recover.

Press **Selected pathway, step by step** to see how a number was calculated, and check in `pathway_coverage.txt` how many interactions could be scored. We would not trust a pathway with only one or two.

## Step 9. Look inside a pathway

Open **Pathway network**, choose *hif-1-alpha transcription factor network(nci/nature)*, press **Draw pathway**, and compare the samples `S01` and `S25`.

| Normoxia (S01) | Severe hypoxia (S25) |
|---|---|
| ![HIF-1 network in normoxia](figures/network_hif1_Normoxia.png) | ![HIF-1 network in severe hypoxia](figures/network_hif1_Severe_hypoxia.png) |

<p align="center"><b>Figure 9.</b> Boxes are molecules (turquoise is up, white is down) and circles are interactions. Arrows to products are blue if they are consistent and dark green if they are not.</p>

HIF1A/ARNT is "up" in both samples, but most of its targets are "up" only in severe hypoxia.

## Step 10. Test the pathways

Open **Pathway tests**:

1. Choose **Two conditions** (1), the condition as **Group 1** (2) and `Normoxia` as **Group 2** (3).
2. Press **Run test** (5) and open the tabs **Activity** and **Consistency** (6).

<p align="center">
  <img src="figures/window/pathway_tests.png" alt="Figure 10. Pathway tests for severe hypoxia against normoxia" width="85%">
</p>

<p align="center"><b>Figure 10.</b> Pathway tests for severe hypoxia against normoxia.</p>

A t test compares the scores. A pathway also counts as active, or consistent, in a sample from a score of 0.5 (4), and Fisher's exact test compares how many samples of each condition reach it. The results are in [`pathway_activity_results.txt`](results/Severe_hypoxia_vs_Normoxia/pathway_activity_results.txt) and [`pathway_consistency_results.txt`](results/Severe_hypoxia_vs_Normoxia/pathway_consistency_results.txt), here for the activity:

| `Metric` | `Pathway_name` | `Pathway_category` | `Score_Severe_hypoxia` | `Score_Normoxia` | `p_value` | `p_adj_BH` | `State_p_value` | `State_p_adj_BH` | `Pathway_state` |
|---|---|---|---:|---:|---:|---:|---:|---:|---|
| activity | glycolysis(reactome) | Metabolism | 0.703 | 0.392 | 2.33e-13 | 2.49e-11 | 7.4e-07 | 0.00076 | Active |
| activity | cell cycle: g1/s check point(biocarta) | Cell Cycle | 0.443 | 0.888 | 2.95e-12 | 2.88e-10 | 6.73e-05 | 0.00419 | Inactive |
| activity | epo signaling pathway(nci/nature) | Signaling Pathways | 0.523 | 0.27 | 0.000121 | 0.0012 | 0.00135 | 0.0513 | not significant |
| activity | hif-1-alpha transcription factor network(nci/nature) | Cellular responses to stimuli | 0.984 | 0.973 | 0.000287 | 0.00264 | 1 | 1 | not significant |

| Column | Meaning |
|---|---|
| `Pathway_category` | Top level of Reactome or section of KEGG; for NCI/Nature and BioCarta assigned by us |
| `Score_<condition>` | Mean score of each condition |
| `p_value`, `p_adj_BH` | Test of the score, p value and adjusted p value |
| `State_p_value`, `State_p_adj_BH` | Test of the state, p value and adjusted p value |
| `Pathway_state` | Active or Consistent in significantly more samples of Group 1, Inactive or Inconsistent in significantly fewer, or "not significant" |

| Pathway | Score | Mild: means | State | Severe: means | Adj. p | State | Reoxygenation: means | State |
|---|---|---|---|---|---:|---|---|---|
| Glycolysis | activity | 0.71 / 0.39 | **Active** | 0.70 / 0.39 | 2.5 × 10<sup>−11</sup> | **Active** | 0.36 / 0.39 | not sig. |
| Glycolysis | consistency | 0.84 / 0.52 | not sig. | 0.83 / 0.52 | 2.9 × 10<sup>−11</sup> | not sig. | 0.49 / 0.52 | not sig. |
| HIF-1-alpha transcription factor network | activity | 0.98 / 0.97 | not sig. | 0.98 / 0.97 | 2.6 × 10<sup>−3</sup> | not sig. | 0.97 / 0.97 | not sig. |
| HIF-1-alpha transcription factor network | consistency | 0.88 / 0.38 | **Consistent** | 0.88 / 0.38 | 3.4 × 10<sup>−19</sup> | **Consistent** | 0.37 / 0.38 | not sig. |
| Cell cycle: G1/S check point | activity | 0.93 / 0.89 | not sig. | 0.44 / 0.89 | 2.9 × 10<sup>−10</sup> | **Inactive** | 0.41 / 0.89 | **Inactive** |
| Cell cycle: G1/S check point | consistency | 0.87 / 0.85 | not sig. | 0.83 / 0.85 | 0.77 | not sig. | 0.84 / 0.85 | not sig. |

*Results against normoxia. The means are given as condition / normoxia.*

Always look at the size of the change. The activity of HIF-1 in severe hypoxia has a small p value, but 0.98 and 0.97 are the same for any practical purpose. Glycolysis shows the opposite. Its consistency goes up clearly, but the state is "not significant", because 9 of the 12 normoxia samples were already just above 0.5.

You can put several conditions into one group with Ctrl + click. Combine only conditions that behave alike for your question.

## Step 11. Heatmap, correlation and survival

- **Pathway heatmap:** set **top %** to 3 and press **Draw heatmap**. The cell cycle pathways form a block that is red in normoxia and mild hypoxia and blue in the other two conditions ([picture](figures/pathways/heatmap_pathways.png)).
- **Correlation:** choose `Lactate_mM` as **Value** on the page **Sample metadata**, then **Correlation with Value** on the page **Pathway tests**.
- **Survival:** choose **Survival**. The samples are split into a high and a low group and compared with Kaplan-Meier curves, a log-rank test and a Cox model [[25](#references), [26](#references)].

| Pathway | Score | Correlation with lactate | Adj. p |
|---|---|---:|---:|
| HIF-1-alpha transcription factor network | consistency | 0.94 | 2.5 × 10<sup>−19</sup> |
| Glycolysis | activity | 0.91 | 1.1 × 10<sup>−15</sup> |
| HIF-1-alpha transcription factor network | activity | 0.65 | 4.5 × 10<sup>−5</sup> |
| Cell cycle: G1/S check point | activity | −0.02 | 0.99 |

| Pathway | Score | Log-rank adj. p | Hazard ratio per SD |
|---|---|---:|---:|
| RORA, B, C and NR1D1 regulate gene expression (first in the list) | consistency | 3.3 × 10<sup>−3</sup> | 2.0 |
| Glycolysis | activity | 0.022 | 1.9 |
| HIF-1-alpha transcription factor network | consistency | 0.017 | 2.1 |
| Cell cycle: G1/S check point | activity | 0.86 | 0.9 |

Shorter survival with active glycolysis was built into the data. The first pathway in the list contains *RORA*, a simulated HIF-1 target, and only follows glycolysis. An association should therefore not be reported as a cause.

# 7. Did we answer our questions?

| Hypothesis | Result | What we saw |
|---|---|---|
| **H1.** Glycolysis | Supported | Activity 0.71 (mild) and 0.70 (severe) against 0.39, state "Active" in both, no change after reoxygenation |
| **H2.** HIF-1 network | Supported | Activity 0.97 to 0.98 in all conditions, consistency 0.88 in both against 0.38 |
| **H3.** Cell cycle | Supported | Activity 0.44 and 0.41 against 0.89, state "Inactive" in both, no change in mild hypoxia |

The differential expression test and the GSEA found all three pathways. Only the consistency showed that HIF-1 is controlled by something that we cannot see in RNA. In a real project we would check this in the laboratory, for example with a Western blot of HIF-1α.

## Optional: correct a batch effect

[`data/counts_with_batch.txt`](data/counts_with_batch.txt) is the same study with a strong difference between two sequencing runs. Load it, open **Batch correction**, choose `Batch` and press **Correct the batch effect**. ComBat [[27](#references), [28](#references)] lowers the variance explained by the run from 22.9% to 0.02%. The differential expression test uses the raw counts with the batch in its model instead of corrected counts, because corrected data can make results look too certain [[29](#references)]. This works only if the batches share conditions. If every condition has its own batch, the two effects cannot be separated and the program stops. Section 5.3 of the user manual explains what you can do then.

<p align="center">
  <img src="figures/batch/batch_pca.png" alt="Figure 11. PCA before (left) and after (right) the correction, colored by sequencing run (top) and by condition (bottom)" width="70%">
</p>

<p align="center"><b>Figure 11.</b> PCA before (left) and after (right) the correction, colored by sequencing run (top) and by condition (bottom).</p>

# 8. Run everything with a script

| File | Use |
|---|---|
| [`scripts/run_tutorial.py`](scripts/run_tutorial.py) | the whole tutorial, all tables and figures |
| [`scripts/run_tutorial.sh`](scripts/run_tutorial.sh) | the three comparisons on the command line |
| [`scripts/run_tutorial.m`](scripts/run_tutorial.m) | the main steps in MATLAB |
| [`scripts/cluster_job.sh`](scripts/cluster_job.sh) | template of a job script for a cluster |
| [`scripts/make_example_data.py`](scripts/make_example_data.py) | makes the example data |

```bash
# with the Python environment active (Section 3.6); about 2 minutes on 2 cores
cd PathOlogist_tutorial
python scripts/run_tutorial.py
```

Add `--state-size 5%`, `--state-size 3`, `--max-overlap 0.30` or `--single-cutoff 2` to the command below to try other criteria for the up/down states (Step 7).

The job script is written for SLURM. For another scheduler, change the lines at its top. PathOlogist finds the CPUs of the job by itself.

One comparison as a single command (about 1 minute):

```bash
cd PathOlogist/python
python -m pathologist run \
    --counts ../../data/counts.txt --samples ../../data/metadata.csv --condition Condition \
    --database nokegg --group1 Severe_hypoxia --group2 Normoxia \
    --qc --deg-gene LDHA --gsea --tests class \
    --save deg=Severe_hypoxia_vs_Normoxia scatter_deg gsea dotplot_activated dotplot_suppressed \
           activity_result consistency_result \
    --out ../../my_results
```

The same in Python:

```python
import sys
sys.path.insert(0, "PathOlogist/python")
from pathologist.session import Session

def main():
    s = Session(database="nokegg")                       # seed 1234
    s.load_counts("data/counts.txt").set_samples("data/metadata.csv")

    s.normalize()                                        # gene analysis
    s.sample_qc()
    s.differential("Severe_hypoxia", "Normoxia")
    s.show_gene("LDHA")                                  # gene of the scatter plot
    s.enrichment()

    s.updown()                                           # pathway analysis, default criteria
    s.pathways()
    s.test("class", group1="Severe_hypoxia", group2="Normoxia")

    s.save(["deg", "scatter_deg", "gsea", "activity_result", "consistency_result"], "my_results",
           names={"deg": "Severe_hypoxia_vs_Normoxia"})   # another file name

if __name__ == "__main__":                               # needed for parallel processing
    main()
```

The seed is 1234, so you should get the numbers in [`results/`](results). Every results folder has a file `run_info.txt` with all settings and versions for your Methods section.

## How parallel processing speeds up the analysis

Three steps consist of many small tasks that do not depend on each other. PathOlogist divides them among several workers, one per CPU core. All other steps take seconds and run on one core.

| Step | How the work is divided | 1 core | 2 cores |
|---|---|---:|---:|
| Up/down states | blocks of genes | 69 s | 33 s |
| GSEA | groups of pathways of the same size | 33 s | 15 s |
| Survival test | blocks of pathways, for large tables only | below 1 s | below 1 s |

*Python version, data of this tutorial. We could not test more than 2 cores.*

- **Python:** the workers are separate processes of the standard library, so nothing has to be installed. Each worker needs about 100 MB of memory. In your own script, keep the line `if __name__ == "__main__":` from the example above. Without it the workers cannot start.
- **MATLAB:** the same steps, and the rank-sum test, use `parfor` with the Parallel Computing Toolbox. Without the toolbox the loops run one after the other and give the same results.

All available cores are used by default, or those of the cluster job. You can choose another number:

```bash
python -m pathologist run --jobs 4 ...      # command line
export PATHOLOGIST_CPUS=4                   # both versions, macOS and Linux
set PATHOLOGIST_CPUS=4                      # both versions, Windows Command Prompt
```

```python
s = Session(database="nokegg", n_jobs=4)    # Python script
```

The number of cores does not change the results, because the random numbers belong to each gene or pathway size and not to the worker.

# 9. Limits

- RNA is not protein. A low consistency can hint at control by protein, but it does not prove it.
- A gene with fewer than 6 samples with reads always gets a single state. Small studies should rely on the gene analysis.
- The states are estimated from all samples together, so do not mix scores of separate analyses.
- The cut-off of 0.5 is our choice, because the original article does not give one.
- The example is much cleaner than real data. Do not expect p values this small in your own study.

# 10. Tools and sources

Versions of 29 December 2026.

## 10.1 Software to install

| Tool | Version needed | Used here | Link |
|---|---|---|---|
| **PathOlogist** | 2026.19 | 2026.19 | [Releases](../../../releases) |
| Python | 3.10 to 3.15 | 3.13.18 | [python.org](https://www.python.org/downloads/) |
| numpy [[10](#references)] | 1.24 or later | 2.6.0 | [numpy.org](https://numpy.org) |
| scipy [[11](#references)] | 1.10 or later | 1.18.1 | [scipy.org](https://scipy.org) |
| matplotlib [[12](#references)] | 3.7 or later | 3.11.2 | [matplotlib.org](https://matplotlib.org) |
| PySide6 [[13](#references)], only for the window | 6.5 or later | 6.12.1 | [doc.qt.io](https://doc.qt.io/qtforpython-6/) |
| MATLAB, for the MATLAB version | R2014b or later | not tested; GNU Octave 8.4 | [mathworks.com](https://www.mathworks.com/products/matlab.html) |
| Statistics and Machine Learning Toolbox | same as MATLAB | not tested | [mathworks.com](https://www.mathworks.com/products/statistics.html) |
| Parallel Computing Toolbox, optional | same as MATLAB | not tested | [mathworks.com](https://www.mathworks.com/products/parallel-computing.html) |
| conda (Miniforge) [[16](#references)], optional | any | – | [github.com/conda-forge](https://github.com/conda-forge/miniforge) |

## 10.2 Methods inside the program

We wrote these methods again in Python and MATLAB, so there is nothing to install. The last column shows the versions with which we compared our results.

| Step | Method | Original software | Compared with |
|---|---|---|---|
| Normalization | TMM [[5](#references)] | [edgeR](https://bioconductor.org/packages/edgeR) [[30](#references)] | edgeR 4.0.16 |
| Transformation, differential expression test | voom, linear model, moderated t test [[6](#references), [21](#references)] | [limma](https://bioconductor.org/packages/limma) [[20](#references)] | limma 3.58.1 |
| Adjusted p values | Benjamini-Hochberg [[22](#references)] | [R](https://www.r-project.org) | R 4.3.3 |
| Enrichment | GSEA [[23](#references)], multilevel p values [[24](#references)] | [fgsea](https://bioconductor.org/packages/fgsea), [clusterProfiler](https://bioconductor.org/packages/clusterProfiler) [[31](#references)] | fgsea 1.41.1, clusterProfiler 4.23.1 |
| Batch correction | ComBat [[27](#references)], ComBat-seq [[32](#references)] | [sva](https://bioconductor.org/packages/sva) [[28](#references)] | formulas in the source code |
| Up/down states, activity, consistency | gamma distributions, pathway scores [[1](#references), [2](#references)] | PathOlogist, 2011 | original MATLAB code and article |
| Survival | Kaplan-Meier [[25](#references)], log-rank test, Cox model [[26](#references)] | – | textbook formulas |

## 10.3 Data

The pathways are in one text file, `pathway_database.txt` in the folder `data` of the program, for human, mouse and rat. The lists at its top (categories, excluded pathways) can be changed with a text editor.

| Source | Version in the program | Newest version | License | Link |
|---|---|---|---|---|
| Reactome [[7](#references)], 1,563 pathways | 96 (April 2026) | 99 (16 December 2026) | CC0 | [reactome.org](https://reactome.org/download-data) |
| NCI/Nature PID [[3](#references)], 221 pathways | final version (2012) | the same | free (BSD-3) | [github.com/NCIP](https://github.com/NCIP/pathway-interaction-database) |
| BioCarta [[33](#references)], 272 pathways | June 2004, as in PID | the same | as distributed with PID | [github.com/NCIP](https://github.com/NCIP/pathway-interaction-database) |
| KEGG [[34](#references), [35](#references)], 246 pathways, not used here | late 2021 | 120.0 (October 2026) | **license needed for some uses** [[19](#references)] | [kegg.jp](https://www.kegg.jp/kegg/pathway.html) |
| Ensembl genes [[17](#references)] | 116, from annotables 0.3.0 [[18](#references)] | 116 | free | [ensembl.org](https://www.ensembl.org) |
| HCOP orthologs [[36](#references)] | September 2022, from babelgene 22.9 [[37](#references)] | not checked | free | [genenames.org](https://www.genenames.org/tools/hcop/) |

We could not reach reactome.org from our test computer and took release 96 from a [public GitHub repository](https://github.com/syedzayyan/reactome_biopax_parser) [[38](#references)]. **Update from the web (Reactome)** on the page **Pathway databases** installs the official, newer file. Your results will then differ a little from ours, so finish the tutorial first.

The example data were simulated with [`scripts/make_example_data.py`](scripts/make_example_data.py). No data of patients or of published studies are used.

# 11. How to cite

Please cite the two articles on PathOlogist [[1](#references), [2](#references)], and the methods and databases that you used, as listed in Sections 10.2 and 10.3. Give the versions from `run_info.txt`.

# References

1. Efroni S, Schaefer CF, Buetow KH. Identification of key processes underlying cancer phenotypes using biologic pathway analysis. PLoS One. 2007;2(5):e425. [doi:10.1371/journal.pone.0000425](https://doi.org/10.1371/journal.pone.0000425)
2. Greenblum SI, Efroni S, Schaefer CF, Buetow KH. The PathOlogist: an automated tool for pathway-centric analysis. BMC Bioinformatics. 2011;12:133. [doi:10.1186/1471-2105-12-133](https://doi.org/10.1186/1471-2105-12-133)
3. Schaefer CF, Anthony K, Krupa S, Buchoff J, Day M, Hannay T, et al. PID: the Pathway Interaction Database. Nucleic Acids Res. 2009;37(Database issue):D674-9. [doi:10.1093/nar/gkn653](https://doi.org/10.1093/nar/gkn653)
4. Irizarry RA, Bolstad BM, Collin F, Cope LM, Hobbs B, Speed TP. Summaries of Affymetrix GeneChip probe level data. Nucleic Acids Res. 2003;31(4):e15. [doi:10.1093/nar/gng015](https://doi.org/10.1093/nar/gng015)
5. Robinson MD, Oshlack A. A scaling normalization method for differential expression analysis of RNA-seq data. Genome Biol. 2010;11(3):R25. [doi:10.1186/gb-2010-11-3-r25](https://doi.org/10.1186/gb-2010-11-3-r25)
6. Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014;15(2):R29. [doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29)
7. Ragueneau E, Gong C, Sinquin P, Sevilla C, Beavers D, Grentner A, et al. The Reactome Knowledgebase 2026. Nucleic Acids Res. 2026;54(D1):D673-81. [doi:10.1093/nar/gkaf1223](https://doi.org/10.1093/nar/gkaf1223)
8. Semenza GL. Hypoxia-inducible factors in physiology and medicine. Cell. 2012;148(3):399-408. [doi:10.1016/j.cell.2012.01.021](https://doi.org/10.1016/j.cell.2012.01.021)
9. Hubbi ME, Semenza GL. Regulation of cell proliferation by hypoxia-inducible factors. Am J Physiol Cell Physiol. 2015;309(12):C775-82. [doi:10.1152/ajpcell.00279.2015](https://doi.org/10.1152/ajpcell.00279.2015)
10. Harris CR, Millman KJ, van der Walt SJ, Gommers R, Virtanen P, Cournapeau D, et al. Array programming with NumPy. Nature. 2020;585(7825):357-62. [doi:10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2)
11. Virtanen P, Gommers R, Oliphant TE, Haberland M, Reddy T, Cournapeau D, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nat Methods. 2020;17(3):261-72. [doi:10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2)
12. Hunter JD. Matplotlib: a 2D graphics environment. Comput Sci Eng. 2007;9(3):90-5. [doi:10.1109/MCSE.2007.55](https://doi.org/10.1109/MCSE.2007.55)
13. The Qt Company. Qt for Python (PySide6) [Internet]. [cited 2026 Dec 28]. Available from: [https://doc.qt.io/qtforpython-6/](https://doc.qt.io/qtforpython-6/)
14. Python Software Foundation. Using Python on Windows [Internet]. [cited 2026 Dec 28]. Available from: [https://docs.python.org/3/using/windows.html](https://docs.python.org/3/using/windows.html)
15. The Qt Company. Qt for Linux: requirements [Internet]. [cited 2026 Dec 28]. Available from: [https://doc.qt.io/qt-6/linux-requirements.html](https://doc.qt.io/qt-6/linux-requirements.html)
16. conda-forge. Miniforge: installer for conda and mamba [Internet]. [cited 2026 Dec 28]. Available from: [https://github.com/conda-forge/miniforge](https://github.com/conda-forge/miniforge)
17. Yates AD, Austine-Orimoloye O, Azov AG, Barba M, Barnes I, Barrera-Enriquez VP, et al. Ensembl 2026. Nucleic Acids Res. 2026;54(D1):D1053-60. [doi:10.1093/nar/gkaf1239](https://doi.org/10.1093/nar/gkaf1239)
18. Turner S. annotables: R data package for annotating/converting gene IDs, version 0.3.0 [Internet]. [cited 2026 Dec 28]. Available from: [https://github.com/stephenturner/annotables](https://github.com/stephenturner/annotables)
19. Kanehisa Laboratories. KEGG: copyright and license [Internet]. [cited 2026 Dec 28]. Available from: [https://www.kegg.jp/kegg/legal.html](https://www.kegg.jp/kegg/legal.html)
20. Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43(7):e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)
21. Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol. 2004;3:Article3. [doi:10.2202/1544-6115.1027](https://doi.org/10.2202/1544-6115.1027)
22. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Methodol. 1995;57(1):289-300. [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
23. Subramanian A, Tamayo P, Mootha VK, Mukherjee S, Ebert BL, Gillette MA, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci U S A. 2005;102(43):15545-50. [doi:10.1073/pnas.0506580102](https://doi.org/10.1073/pnas.0506580102)
24. Korotkevich G, Sukhov V, Budin N, Shpak B, Artyomov MN, Sergushichev A. Fast gene set enrichment analysis. bioRxiv [Preprint]. 2021:060012. [doi:10.1101/060012](https://doi.org/10.1101/060012)
25. Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. J Am Stat Assoc. 1958;53(282):457-81. [doi:10.1080/01621459.1958.10501452](https://doi.org/10.1080/01621459.1958.10501452)
26. Cox DR. Regression models and life-tables. J R Stat Soc Series B Methodol. 1972;34(2):187-220. [doi:10.1111/j.2517-6161.1972.tb00899.x](https://doi.org/10.1111/j.2517-6161.1972.tb00899.x)
27. Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. Biostatistics. 2007;8(1):118-27. [doi:10.1093/biostatistics/kxj037](https://doi.org/10.1093/biostatistics/kxj037)
28. Leek JT, Johnson WE, Parker HS, Jaffe AE, Storey JD. The sva package for removing batch effects and other unwanted variation in high-throughput experiments. Bioinformatics. 2012;28(6):882-3. [doi:10.1093/bioinformatics/bts034](https://doi.org/10.1093/bioinformatics/bts034)
29. Nygaard V, Rødland EA, Hovig E. Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. Biostatistics. 2016;17(1):29-39. [doi:10.1093/biostatistics/kxv027](https://doi.org/10.1093/biostatistics/kxv027)
30. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics. 2010;26(1):139-40. [doi:10.1093/bioinformatics/btp616](https://doi.org/10.1093/bioinformatics/btp616)
31. Wu T, Hu E, Xu S, Chen M, Guo P, Dai Z, et al. clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. Innovation (Camb). 2021;2(3):100141. [doi:10.1016/j.xinn.2021.100141](https://doi.org/10.1016/j.xinn.2021.100141)
32. Zhang Y, Parmigiani G, Johnson WE. ComBat-seq: batch effect adjustment for RNA-seq count data. NAR Genom Bioinform. 2020;2(3):lqaa078. [doi:10.1093/nargab/lqaa078](https://doi.org/10.1093/nargab/lqaa078)
33. Nishimura D. BioCarta. Biotech Softw Internet Rep. 2001;2(3):117-20. [doi:10.1089/152791601750294344](https://doi.org/10.1089/152791601750294344)
34. Kanehisa M, Furumichi M, Sato Y, Matsuura Y, Ishiguro-Watanabe M. KEGG: biological systems database as a model of the real world. Nucleic Acids Res. 2025;53(D1):D672-7. [doi:10.1093/nar/gkae909](https://doi.org/10.1093/nar/gkae909)
35. Kanehisa M, Goto S. KEGG: Kyoto Encyclopedia of Genes and Genomes. Nucleic Acids Res. 2000;28(1):27-30. [doi:10.1093/nar/28.1.27](https://doi.org/10.1093/nar/28.1.27)
36. Yates B, Gray KA, Jones TEM, Bruford EA. Updates to HCOP: the HGNC comparison of orthology predictions tool. Brief Bioinform. 2021;22(6):bbab155. [doi:10.1093/bib/bbab155](https://doi.org/10.1093/bib/bbab155)
37. Dolgalev I. babelgene: gene orthologs for model organisms in a tidy data format, version 22.9 [Internet]. [cited 2026 Dec 28]. Available from: [https://igordot.github.io/babelgene/](https://igordot.github.io/babelgene/)
38. syedzayyan. reactome_biopax_parser: BioPAX files of Reactome release 96 [Internet]. [cited 2026 Dec 28]. Available from: [https://github.com/syedzayyan/reactome_biopax_parser](https://github.com/syedzayyan/reactome_biopax_parser)
