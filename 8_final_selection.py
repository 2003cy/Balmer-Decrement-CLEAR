"""Final sample (was 8_1.ipynb): has_profile & galaxy & not rejected by visual inspection.

Rejected objects are the {subfield}_{id}.png files in <output_dir>/plots/manual_selected.
With --previous <master_table.fits> of an earlier run, objects that now pass has_profile but
were not inspected before are listed in to_inspect.txt and their plots copied to plots/to_inspect.
"""
import argparse
import os
import re
import shutil
from pathlib import Path

import yaml
from astropy.table import Table

OUT = yaml.safe_load(open('snakemake/config.yaml'))['output_dir']


def obj_key(obj):
    return (obj['subfield'].lower(), str(obj['id']).zfill(5))


def rejected(folder):
    pairs = set()
    for f in Path(folder).glob('*.png'):
        m = re.match(r'([a-z0-9]+)_(\d+)\.png', f.name)
        if m:
            pairs.add((m.group(1), m.group(2)))
    return pairs


def main():
    parser = argparse.ArgumentParser(description="Final sample selection.")
    parser.add_argument('--previous', type=str, default=None, help='master_table.fits of an earlier (inspected) run')
    args = parser.parse_args()

    master_table = Table.read(f'{OUT}/master_table.fits')
    rej = rejected(f'{OUT}/plots/manual_selected')
    master_table['manual_select'] = [-99 if obj_key(o) in rej else 1 for o in master_table]
    passing = (master_table['has_profile'] == 1) & (master_table['tag'] == 'gxy')
    sel = master_table[passing & (master_table['manual_select'] == 1)]
    sel.write(f'{OUT}/selected_objects.fits', overwrite=True)
    print(f"has_profile & gxy: {passing.sum()};  rejected by inspection: {len(rej)};  final sample: {len(sel)}")

    if args.previous:
        prev = Table.read(args.previous)
        inspected = {obj_key(o) for o in prev[(prev['has_profile'] == 1) & (prev['tag'] == 'gxy')]}
        new = [obj_key(o) for o in master_table[passing] if obj_key(o) not in inspected]
        os.makedirs(f'{OUT}/plots/to_inspect', exist_ok=True)
        with open(f'{OUT}/to_inspect.txt', 'w') as f:
            for subfield, id_ in new:
                f.write(f'{subfield}_{id_}\n')
                src = f'{OUT}/plots/diagnostic_plot_all/{subfield}_{id_}.png'
                if os.path.exists(src):
                    shutil.copy(src, f'{OUT}/plots/to_inspect/')
        print(f"not inspected before: {len(new)}  -> {OUT}/to_inspect.txt, {OUT}/plots/to_inspect/")


if __name__ == "__main__":
    main()
