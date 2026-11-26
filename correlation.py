from astropy.table import Table
import numpy as np

print("running...")
stars = Table.read("combined.fits")
corr_dic = {}
cols = stars.colnames

for i in range(len(cols)):
    for j in range(i+1, len(cols)):
        one_col = cols[i]
        two_col = cols[j]
        skip_cols = ["source_id", "random_index", "classprob_dsc_combmod_star"]

        if (one_col in skip_cols) or (two_col in skip_cols):
            continue

        corr = np.corrcoef(stars[one_col], stars[two_col])[0, 1]
        corr_dic[f"{one_col} + {two_col}"] = float(corr)

for key, value in sorted(corr_dic.items(), key=lambda item: item[1], reverse=True):
    print(f"{key}: {value}")


print(f"column names: \n\n {stars.colnames}")

"""
print("\n")

for column in stars.columns.values():
    print(f"column info: \n{column.info()}")

print(f"first 5 rows: \n{stars[:5]}")
"""
