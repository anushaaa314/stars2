from astroquery.gaia import Gaia
import glob 
from astropy.table import Table, vstack
import time
from pathlib import Path

print("running... ")

BATCH_SIZE = 50000
MIN_ROWS = 1000000
RETRIES = 20
OUTPUT = Path("gaia_fits_batches")
OUTPUT.mkdir(exist_ok=True)
Gaia.ROW_LIMIT = -1

batch_files = sorted(OUTPUT.glob("batch_*.fits")) 
total_downloaded = 0 
last_ri = -1

for file in batch_files :
    table = Table.read(file, format="fits")
    if "random_index" not in table.colnames:
        raise ValueError(f"{file} file doesn't have a random index column " +
            "(cough cough gaia pls load faster) can't resume from it")
    total_downloaded += len(table)
    last_ri = max(last_ri, int(max(table["random_index"])))

counter = len(batch_files) + 1

while total_downloaded < MIN_ROWS:
    batch_size = min(BATCH_SIZE, MIN_ROWS - total_downloaded)

    query = f"""
    SELECT TOP {batch_size}
        source_id, 
        random_index,
        ra, 
        dec, 
        parallax, 
        phot_g_mean_mag,
        phot_bp_mean_mag,
        phot_rp_mean_mag,
        radial_velocity,
        teff_gspphot,
        logg_gspphot,
        mh_gspphot,
        distance_gspphot,
        pmra, 
        pmdec, 
        classprob_dsc_combmod_star
    FROM gaiadr3.gaia_source
    WHERE random_index > {last_ri}
        AND classprob_dsc_combmod_star > 0.8
        AND visibility_periods_used >= 10
        AND ruwe < 1.4
        AND astrometric_params_solved IN (31, 95)
        AND duplicated_source = FALSE
        AND parallax > 0 
        AND ra IS NOT NULL
        AND dec IS NOT NULL
        AND phot_g_mean_mag IS NOT NULL
        AND phot_bp_mean_mag IS NOT NULL 
        AND phot_rp_mean_mag IS NOT NULL
        AND teff_gspphot IS NOT NULL
        AND logg_gspphot IS NOT NULL
        AND radial_velocity IS NOT NULL
        AND mh_gspphot IS NOT NULL
        AND distance_gspphot > 0 
        AND pmra IS NOT NULL
        AND pmdec IS NOT NULL
        AND parallax_over_error > 5
        AND ra_error < 2
        AND dec_error < 2
        AND pmra_error < 1
        AND pmdec_error < 1
        AND phot_g_mean_flux_over_error > 10
        AND phot_bp_mean_flux_over_error > 10
        AND phot_rp_mean_flux_over_error > 10
        AND classprob_dsc_combmod_star >= 0.8
        AND teff_gspphot_upper - teff_gspphot_lower < 900
        AND logg_gspphot_upper - logg_gspphot_lower < .9
        AND mh_gspphot_upper - mh_gspphot_lower < 0.5
        AND (distance_gspphot_upper - distance_gspphot_lower)
            / distance_gspphot < 0.5
        ORDER BY random_index
    """

    success = False

    for attempt in range (1, RETRIES + 1):
        try: 
            job = Gaia.launch_job_async(query, dump_to_file=False, )
            results = job.get_results()

            if len(results) == 0: 
                print("no matching stars found")
                success = True
                total_downloaded = MIN_ROWS
                break

            batch_table = Table(results)
            batch_path = OUTPUT/f"batch_{counter:04d}.fits"
            temporary = OUTPUT/f"batch_{counter:04d}.tmp"

            batch_table.write(temporary, format="fits", overwrite=True)
            temporary.replace(batch_path)

            last_ri = int(batch_table["random_index"].max())
            total_downloaded += len(batch_table)

            print(f"batch {counter} successful!")
            counter += 1
            success = True
            break

        except Exception as noooooo:
            print(f"attempt {attempt} failed: {noooooo}")

            if attempt < RETRIES:
                print(f"Retrying in 15 seconds")
                time.sleep(15)

    if not success: 
        print("ooop sorry gaia could not complete the batch")
        print("however, all previous batched are saved!")
        print("run it again?")
        break

    time.sleep(2)

print("\ncombining all saved fits files")
batch_files = sorted(OUTPUT.glob("batch_*.fits"))

tables = [Table.read(file, format="fits") for file in batch_files]
combined = vstack(tables, metadata_conflicts="silent")
combined.write("combined.fits", format="fits", overwrite=True)

print(f"done! total merged rows: {len(combined)}")
print("saved as combined.fits")