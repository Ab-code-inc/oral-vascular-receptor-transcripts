#!/usr/bin/env python3
"""Calculate condition-specific CLR bead-capture medians from the Kotliar et al. deposit.

Run: python3 beads.py endog_well_info.csv endog_mfi.csv bead_summary.csv
Source data: https://doi.org/10.17044/scilifelab.24999260 (CC BY 4.0).
Each counted well has a distinct samp_name in both deposited files. Rows with an
exclusion flag of 1 are omitted from medians. The inputs already contain
signal-to-background ratios. Replicate labels are the deposit's biogrep field.
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median


KEYS = ('cell_type', 'gpcr', 'ramp', 'detection_ab')
CAPTURES = ('CALCRL_27', 'CALCRL_29')
FIELDS = (*KEYS, 'deposited_wells', 'eligible_wells', 'eligible_biogrep_labels',
          'median_CALCRL_27_signal_to_background', 'median_CALCRL_29_signal_to_background')


def keyed_rows(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        rows = {}
        for row in csv.DictReader(stream):
            name = row['samp_name']
            if not name or name in rows:
                raise ValueError(f'Missing or duplicate samp_name: {name!r} in {path}')
            rows[name] = row
    return rows


def summarize(metadata_path, intensity_path):
    metadata = keyed_rows(metadata_path)
    intensities = keyed_rows(intensity_path)
    groups = defaultdict(list)
    for name, row in metadata.items():
        if name not in intensities:
            raise ValueError(f'Missing signal record for annotated well {name}')
        if row['exclude'] not in ('1', '0', '', 'NA'):
            raise ValueError(f'Unrecognised exclusion flag in {name}')
        groups[tuple(row[k] for k in KEYS)].append(row)
    for key, annotated in sorted(groups.items()):
        eligible = [r for r in annotated if r['exclude'] != '1']
        replicate_labels = {r['biogrep'] for r in eligible} - {'', 'NA'}
        values = []
        for capture in CAPTURES:
            ratios = [float(intensities[r['samp_name']][capture]) for r in eligible]
            values.append(round(median(ratios), 2) if ratios else None)
        yield [*key, len(annotated), len(eligible),
               len(replicate_labels) if replicate_labels else None, *values]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('metadata', type=Path)
    parser.add_argument('intensities', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    with args.output.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(FIELDS)
        writer.writerows(summarize(args.metadata, args.intensities))


if __name__ == '__main__':
    main()
