from astroquery.gaia import Gaia
from astropy.table import Table, join, vstack
import time
from pathlib import Path

print("running... ")

BATCH_SIZE = 1
MIN_ROWS = 5
RETRIES = 8
OUTPUT = Path("gaia_fits_batches")
OUTPUT.mkdir(exist_ok=True)
Gaia.ROW_LIMIT = -1

batch_files = sorted(OUTPUT.glob("batch_*.fits")) 
total_downloaded = 0 
last_parallax = None
last_source_id = None

for file in batch_files:
    table = Table.read(file, format="fits")
    if "parallax" not in table.colnames or "source_id" not in table.colnames:
        raise ValueError(f"{file} file doesn't have a parallax or source_id column " +
            "(cough cough gaia pls load faster) can't resume from it")
    total_downloaded += len(table)

if batch_files:
    last_table = Table.read(batch_files[-1], format="fits")
    if len(last_table) > 0:
        last_parallax = float(last_table["parallax"][-1])
        last_source_id = int(last_table["source_id"][-1])

counter = len(batch_files) + 1

while total_downloaded < MIN_ROWS:
    batch_size = min(BATCH_SIZE, MIN_ROWS - total_downloaded)

    parallax_point = ""
    if last_parallax is not None:
        parallax_point = f"""
            AND (
                g.parallax < {last_parallax} 
                OR (
                    g.parallax = {last_parallax}
                    AND g.source_id > {last_source_id}
                    )
                )
            """

    gaia_query = f"""
    SELECT TOP {batch_size}
        ra,
        dec,
        parallax,
        source_id,
        ref_epoch,
        visibility_periods_used,
        phot_g_mean_mag,
        phot_bp_mean_mag,
        phot_rp_mean_mag,
        bp_rp,
        classprob_dsc_combmod_star
    FROM gaiadr4.gaia_source
    WHERE visibility_periods_used >= 10
        AND ruwe < 1.32
        AND parallax IS NOT NULL
        AND parallax > 0
        AND parallax_over_error > 5
        AND ra IS NOT NULL
        AND dec IS NOT NULL
        AND ra_error < 2
        AND dec_error < 2
        AND phot_g_mean_mag IS NOT NULL
        AND phot_bp_mean_mag IS NOT NULL
        AND phot_rp_mean_mag IS NOT NULL
        AND bp_rp IS NOT NULL
        AND phot_g_mean_flux_over_error > 10
        AND phot_bp_mean_flux_over_error > 10
        AND phot_rp_mean_flux_over_error > 10
        AND classprob_dsc_combmod_star > 0.90
        {parallax_point}
    ORDER BY parallax DESC, source_id ASC
    """

    success = False
    for attempt in range (1, RETRIES + 1):
        try: 
            job_gaia = Gaia.launch_job_async(gaia_query, dump_to_file=False, )
            results_gaia = job_gaia.get_results()

            if len(results_gaia) == 0: 
                print("no matching stars found")
                success = True
                total_downloaded = MIN_ROWS
                break

            batch_table_gaia = Table(results_gaia)

            last_parallax = float(batch_table_gaia["parallax"][-1])
            last_source_id = int(batch_table_gaia["source_id"][-1])
            source_ids = ",".join(map(str, batch_table_gaia["source_id"]))

            rvs_query = f"""
            SELECT
                source_id,
                rv_atm_param_star_teff,
                rv_atm_param_star_logg,
                rv_atm_param_star_fe_h
            FROM gaiadr4.all_source_rvs
            WHERE source_id IN ({source_ids})
                AND rv_atm_param_star_teff IS NOT NULL
                AND rv_atm_param_star_logg IS NOT NULL  
                AND rv_atm_param_star_fe_h IS NOT NULL
            """
            job_rvs = Gaia.launch_job_async(rvs_query, dump_to_file=False)
            results_rvs = job_rvs.get_results()

            if len(results_rvs) == 0: 
                print("no matching stars found")
                success = True
                total_downloaded = MIN_ROWS
                break

            batch_table_rvs = Table(results_rvs)
            combined_batch = join(batch_table_gaia, batch_table_rvs, keys="source_id", join_type="inner")

            batch_path = OUTPUT / f"batch_{counter}.fits"
            temporary = OUTPUT / f"batch_{counter}.fits.tmp"
            combined_batch.write(temporary, format="fits", overwrite=True)
            temporary.replace(batch_path)

            total_downloaded += len(batch_table_gaia)
            print(f"batch {counter} successful!")
            print(f"downloaded {len(batch_table_gaia)} gaia_sources")
            print(f"downloaded {len(batch_table_rvs)} rvs_sources")
            print(f"combined {len(combined_batch)} sources")

            counter += 1
            success = True
            break

        except Exception as error:

            print(f"Attempt {attempt} failed.")
            print("Error type:", type(error).__name__)
            print("Error message:", repr(error))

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