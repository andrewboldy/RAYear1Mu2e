"""Shared histogram definitions for the Python and native ROOT master reports."""
import csv
from pathlib import Path
import re


def specifications():
    with Path(__file__).with_name('extrapolation_histograms.tsv').open() as stream:
        return list(csv.DictReader((line for line in stream if not line.startswith('#')),
                    fieldnames=('study', 'tree', 'field', 'selection', 'title', 'xlabel', 'kind'), delimiter='\t'))


def selected_values(columns, spec):
    """Broadcast scalar/vector selections before flattening aligned foil vectors."""
    import awkward as ak
    import numpy as np
    values = columns[spec['field']]
    mask = np.isfinite(values)
    for clause in filter(None, spec['selection'].split('&&')):
        match = re.fullmatch(r'(\w+)==(-?\d+)', clause)
        if not match:
            raise ValueError(f'Unsupported histogram selection: {clause}')
        field, number = match.groups()
        mask = mask & (columns[field] == int(number))
    return ak.to_numpy(ak.flatten(values[mask], axis=None))


def write_pdfs(filename, output_dir, studies=('foil', 'timing', 'length')):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    import numpy as np
    import uproot

    specs = specifications()
    with uproot.open(filename) as source:
        for study in studies:
            cache = {}
            with PdfPages(Path(output_dir) / f'{study}.pdf') as pdf:
                for spec in (s for s in specs if s['study'] == study):
                    if spec['tree'] not in cache:
                        cache[spec['tree']] = source[spec['tree']].arrays(library='ak')
                    values = selected_values(cache[spec['tree']], spec)
                    fig, ax = plt.subplots(figsize=(10, 7))
                    if len(values):
                        if spec['kind'] == 'category':
                            keys, counts = np.unique(values, return_counts=True)
                            ax.bar(np.arange(len(keys)), counts)
                            ax.set_xticks(np.arange(len(keys)), [str(int(k)) for k in keys], rotation=45)
                        else:
                            ax.hist(values, bins=60, color='#245b78')
                            if values.min() <= 0 <= values.max():
                                ax.axvline(0, color='black', linewidth=.8, linestyle='--')
                    else:
                        ax.text(.5, .5, 'No finite selected entries', ha='center', transform=ax.transAxes)
                    ax.set(title=spec['title'], xlabel=spec['xlabel'], ylabel=f'Entries (finite selected N={len(values)})')
                    fig.text(.02, .02, f"Selection: {spec['selection'] or 'all rows'} | {Path(filename).name}", fontsize=8)
                    fig.tight_layout(rect=(0, .04, 1, 1))
                    pdf.savefig(fig)
                    plt.close(fig)
