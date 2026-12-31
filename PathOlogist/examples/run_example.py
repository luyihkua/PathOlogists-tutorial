"""The example of the user manual as a script. It works on every computer:

    python examples/run_example.py

The results are written to examples/results_python.
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'python'))

from pathologist.session import Session  # noqa: E402


def main():
    s = Session()  # seed 1234, all CPUs, all pathway databases
    s.load_counts(HERE / 'simulated_counts.txt').set_samples(HERE / 'simulated_metadata.csv')
    s.designate('Condition', 'Arm')

    # gene analysis
    s.normalize()
    s.sample_qc()
    s.differential('treated', 'control')
    s.show_gene('SULT2A1')  # gene of the scatter plot
    s.enrichment()
    s.dotplots(top=20)

    # pathway analysis
    s.updown()
    s.pathways()
    s.test('class', group1='treated', group2='control')

    s.save(
        ['qc_pca', 'deg', 'volcano_deg', 'scatter_deg', 'gsea', 'dotplot_activated',
         'dotplot_suppressed', 'udp', 'activity', 'consistency', 'activity_result', 'consistency_result'],
        HERE / 'results_python',
        names={'deg': 'deg_treated_against_control'},  # optional: another name than the usual one
    )


if __name__ == '__main__':  # needed for parallel processing
    main()
