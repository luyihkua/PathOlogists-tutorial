"""Simulate the example data of the PathOlogist tutorial.

    python scripts/make_example_data.py PathOlogist/data data

Four conditions, 46 samples, 12,000 genes. Three changes are built in on purpose:
  glycolysis     enzymes on in mild and severe hypoxia
  hif_targets    target genes of HIF-1 on in mild and severe hypoxia; HIF1A and ARNT do not change
  cell_cycle     cell cycle genes off in severe hypoxia and after reoxygenation
In addition, 400 genes have random differences between the conditions, as genes in
real data would. The data are not real and must not be used to draw biological conclusions.
"""
import re
import sys
from pathlib import Path

import numpy as np

SEED = 1234
N_GENES = 12000
CONDITIONS = {'Normoxia': 12, 'Mild_hypoxia': 12, 'Severe_hypoxia': 12, 'Reoxygenation': 10}
OXYGEN = {'Normoxia': 21, 'Mild_hypoxia': 5, 'Severe_hypoxia': 1, 'Reoxygenation': 21}
PROGRAMS = {
    'glycolysis': (
        'HK1 HK2 HK3 HKDC1 GPI PFKL PFKM PFKP ALDOA ALDOB ALDOC TPI1 GAPDH GAPDHS PGK1 PGK2 PGAM1 '
        'PGAM2 ENO1 ENO2 ENO3 ENO4 PKM PKLR BPGM PFKFB3 PFKFB4 LDHA',
        ('Mild_hypoxia', 'Severe_hypoxia'),
    ),
    'hif_targets': (
        'ADM SERPINE1 CA9 CITED2 BHLHE41 BHLHE40 LEP ITGB2 EGLN1 EGLN3 PLIN2 VEGFA SLC2A1 EDN1 '
        'PGM1 ENG CXCL12 NDRG1 RORA BNIP3 EPO NT5E HIGD1A',
        ('Mild_hypoxia', 'Severe_hypoxia'),
    ),
    'cell_cycle': (
        'CCNE1 CCNE2 CDK2 E2F1 CCNA1 CCNA2 CDK1 CCNB1 CCNB2 CDC25A CDC25C CDC6 CDT1 MCM2 MCM3 MCM4 '
        'MCM5 MCM6 MCM7 PCNA RRM2 TYMS DHFR SKP2 CKS1B MKI67 TOP2A PLK1 AURKA AURKB CDC20 BUB1 '
        'BUB1B ORC1 CDC45 GINS1 GINS2 POLA1 POLE',
        ('Normoxia', 'Mild_hypoxia'),
    ),
}
# partners that must be there in all conditions
ALWAYS_ON = (
    'HIF1A ARNT EP300 CREBBP SP1 HDAC7 JUN FOS GATA2 SMAD3 SMAD4 AKT1 NCOA1 RB1 TFDP1 CCND1 CDK4 '
    'CDK6 CDK7 CCNH MNAT1 MYC MAX SKP1 CUL1 ABL1 HDAC1 TP53 ATM ATR GSK3B NPM1 MCL1 PGAM5 ACTB'
)


def main(program_data, out):
    rng = np.random.default_rng(SEED)
    names, used = {}, set()
    for line in open(program_data / 'gene_ids_human.txt', encoding='utf-8'):
        ens, entrez, symbol = (line.rstrip('\n').split('\t') + [''] * 4)[1:4]
        if entrez.isdigit() and ens.startswith('ENSG') and entrez not in names and ens not in used:
            names[entrez] = (ens, symbol)
            used.add(ens)
    by_symbol = {s: e for e, (_, s) in names.items()}
    in_pathways = set()
    for line in open(program_data / 'pathway_database.txt', encoding='utf-8'):
        c = line.split('\t')
        if c[0] in ('Reactome', 'NCI/Nature', 'BioCarta'):
            in_pathways |= set(re.findall(r'LL:(\d+)', c[6]))  # column Genes_human
    member = {}
    for p, (text, _) in PROGRAMS.items():
        for s in text.split():
            member[by_symbol[s]] = p
    genes = [g for g in names if g in in_pathways or g in member]
    rest = [g for g in names if g not in set(genes) and names[g][1]]
    genes += list(rng.choice(rest, N_GENES - len(genes), replace=False))
    genes.sort(key=int)
    always = {by_symbol[s] for s in ALWAYS_ON.split()}

    # samples
    cond = np.repeat(list(CONDITIONS), list(CONDITIONS.values()))
    n = len(cond)
    sample = np.array([f'S{i + 1:02d}' for i in range(n)])
    batch = np.array([('run1', 'run2')[i % 2] for i in range(n)])
    library = rng.uniform(14e6, 28e6, n)
    library[sample == 'S17'] = 2.1e6  # one shallow sample, to be found in the QC

    # mean expression in log2 counts per million
    G = len(genes)
    kind = rng.choice(['on', 'off', 'low', 'switch'], G, p=[0.66, 0.14, 0.12, 0.08])
    M = np.empty((G, n))
    state = {p: np.isin(cond, on) for p, (_, on) in PROGRAMS.items()}
    slip = {p: rng.random((G, n)) < 0.07 for p in PROGRAMS}
    drift = rng.choice(G, 400, replace=False)  # random, unrelated differences
    small = dict(zip(drift, rng.normal(0, 0.8, (400, len(CONDITIONS)))))
    column = {c: i for i, c in enumerate(CONDITIONS)}
    truth = []
    for i, g in enumerate(genes):
        if g in member:
            up = state[member[g]] ^ slip[member[g]][i]
            high = rng.uniform(5.5, 8.5)
            M[i] = np.where(up, high, high - rng.uniform(3.2, 4.4))
            if names[g][1] == 'CA9':  # no reads at all where it is off
                M[i] = np.where(state[member[g]], 5.5, -12)
            truth.append((names[g][1], g, names[g][0], member[g]))
            continue
        k = 'on' if g in always else kind[i]
        if k == 'on':
            M[i] = max(3.2, rng.normal(5.6, 1.4))
        elif k == 'off':
            M[i] = rng.uniform(-9, -4)
        elif k == 'low':
            M[i] = rng.uniform(-3, 1)
        else:  # two states, not related to the condition
            hi = rng.uniform(5, 8)
            M[i] = np.where(rng.random(n) < rng.uniform(0.3, 0.7), hi, hi - rng.uniform(3, 4.5))
        if i in small and g not in always:
            M[i] += np.array([small[i][column[c]] for c in cond])
    M += rng.normal(0, 0.18, (G, n))

    def counts(mean):
        cpm = 2.0**mean
        mu = cpm / cpm.sum(0) * library
        size = 1 / rng.gamma(12, 1 / 140, (G, 1)).clip(0.03, 0.25)  # negative binomial
        return rng.poisson(rng.gamma(size, mu / size))

    # clinical values that follow the built-in changes
    glyc = state['glycolysis'].astype(float)
    cyc = state['cell_cycle'].astype(float)
    lactate = np.round(2.0 + 3.5 * glyc + 1.0 * (cond == 'Severe_hypoxia') + rng.normal(0, 0.9, n).clip(-1.5), 2)
    time = rng.exponential(1500 * np.exp(-1.3 * glyc))
    follow = rng.uniform(300, 1500, n)
    censor = (time > follow).astype(int)  # 1 = censored
    days = np.maximum(20, np.round(np.minimum(time, follow))).astype(int)
    sex, age = rng.choice(['F', 'M'], n), rng.integers(38, 76, n)

    Y = counts(M)
    out.mkdir(parents=True, exist_ok=True)

    def write(file, X):
        with open(out / file, 'w', encoding='utf-8', newline='\n') as h:
            h.write('gene_id\tgene_name\t' + '\t'.join(sample) + '\n')
            for g, x in zip(genes, X):
                h.write(f'{names[g][0]}\t{names[g][1]}\t' + '\t'.join(map(str, x)) + '\n')

    write('counts.txt', Y)
    # the same study with a strong effect of the sequencing run
    shift = rng.normal(0, 1.3, (G, 1)) * (batch == 'run2')
    write('counts_with_batch.txt', counts(M + shift))
    with open(out / 'metadata.csv', 'w', encoding='utf-8', newline='\n') as h:
        h.write('sample_id,Condition,Oxygen_percent,Batch,Sex,Age,Lactate_mM,Survival,Censor\n')
        for j in rng.permutation(n):  # the order of the samples does not matter
            h.write(
                f'{sample[j]},{cond[j]},{OXYGEN[cond[j]]},{batch[j]},{sex[j]},{age[j]},{lactate[j]},'
                f'{days[j]},{censor[j]}\n'
            )
    with open(out / 'built_in_changes.txt', 'w', encoding='utf-8', newline='\n') as h:
        h.write('Symbol\tEntrez_ID\tEnsembl_ID\tProgram\tOn_in\n')
        for s, g, e, p in sorted(truth, key=lambda t: (t[3], t[0])):
            h.write(f'{s}\t{g}\t{e}\t{p}\t{", ".join(PROGRAMS[p][1])}\n')
    print(f'{G:,} genes x {n} samples, {len(truth)} genes with a built-in change, {censor.sum()} censored')


if __name__ == '__main__':
    main(Path(sys.argv[1]), Path(sys.argv[2]))
