from astropy.io import fits
from astropy.table import Table
from tqdm.auto import tqdm
import numpy as np
import os
import yaml

OUT = yaml.safe_load(open('snakemake/config.yaml'))['output_dir']  # revision: output directory from the config

def collect_results():
    profiles_dir = f'{OUT}/data_radial_profiles/'
    fits_files = [os.path.join(profiles_dir, f) for f in os.listdir(profiles_dir) if f.endswith('.fits')]
    rows = []

    for file_path in fits_files:
        with fits.open(file_path) as hdul:
            obj_row = Table(hdul[1].data)[0]
            rows.append(obj_row)
    master_table = Table(rows=rows)

    has_profile_lis = []
    for obj in tqdm(master_table):
            r = obj['distance'] #arcsec
            ha = obj['ha']; ha_err = obj['ha_err']; ha_limit=obj['ha_limit']
            hb = obj['hb']; hb_err = obj['hb_err']; hb_limit=obj['hb_limit']
            
            err_ha = np.sqrt(ha_err**2 + ha_limit**2)
            err_hb = np.sqrt(hb_err**2 + hb_limit**2)
            #first manual selection based on sn_limit
            mask_r = (r < 2*obj['re']) #within 2 re
            mask_sb = (ha>err_ha) & (hb>err_hb)
            if len(r[mask_r & mask_sb]) >= 2:
                    has_profile = 1
            else:
                    has_profile = 0
            has_profile_lis.append(has_profile)

    master_table['has_profile'] = has_profile_lis
    print('initial selection based on radial 2 sigma sb limit',len(master_table[master_table['has_profile'] == 1]))
    master_table.write(f'{OUT}/master_table.fits', overwrite=True)
    return master_table


def copy_diagnostic_plots(master_table):
    src_dir   = f'{OUT}/plots/diagnostic_plot_all'
    trget_dir = f'{OUT}/plots/diagnostic_plot_selected'
    if os.path.exists(trget_dir):
        #remove existing directory
        os.system(f"rm -r {trget_dir}")
    os.makedirs(trget_dir, exist_ok=True)

    for obj in tqdm(master_table[master_table['has_profile'] == 1]):
            #copy diagnostic plots to a separate folder for easier manual inspection
            src_plot = f"{src_dir}/{obj['subfield'].lower()}_{str(obj['ID']).zfill(5)}.png"
            trget_plot = f"{trget_dir}/{obj['subfield'].lower()}_{str(obj['ID']).zfill(5)}.png"
            os.system(f"cp {src_plot} {trget_plot}")

def main():
    print("Collecting results from radial profile fitting...")
    master_table = collect_results()
    print("Copying diagnostic plots for selected objects...")
    copy_diagnostic_plots(master_table)
    
if __name__ == "__main__":
    main()