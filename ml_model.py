from astropy.io import fits
from astropy.table import Table

with fits.open("combined.fits") as hdul:
    hdul.info()

stars = Table.read("combined.fits")
print(f"column names: \n\n {stars.colnames}")

print("\n")

for column in stars.columns.values():
    print(f"column info: \n\n{column.info()}")

print(f"first 5 rows: \n\n {stars[:5]}")