from astropy.table import Table

stars = Table.read("combined.fits")
print(f"column names: \n\n {stars.colnames}")

print("\n")

for column in stars.columns.values():
    print(f"column info: \n\n{column.info()}")

print(f"first 5 rows: \n\n {stars[:5]}")