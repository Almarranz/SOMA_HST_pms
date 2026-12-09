"""
Query the 2MASS All-Sky Point Source Catalog (IRSA TAP table fp_2mass.fp_psc,
the same catalog as Gator fp_psc / VizieR II/246) in a cone of 0.035 deg
radius around a user-defined centre, and save the result as CSV.

Data access: direct HTTP request to the IRSA TAP synchronous endpoint.
Only requires: requests, astropy (no pyvo, no astroquery).

Usage:
    python query_2mass.py                   # uses the default centre below
    python query_2mass.py 280.7421 -4.2327  # override centre (deg)

Default centre: RA = 18:42:58.0997, Dec = -04:13:57.636
"""

import io
import sys

import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.table import Table

# ---------------------------------------------------------------- settings ---
mainstars = Table.read('/Users/amartinez/Desktop/Projects/SOMA_HST_pm/SOMA_HST_pms_variability/MainStarsReg/main_stars.txt', format = 'ascii')
zones = [ 'AFGL5180','G028.20-00.05', 'G032.03+00.05', 'G339.88-01.26', 'G35.2-0.74N','IRAS07299-1651', 'IRAS16562-3959']

zone = zones[1]
sel = mainstars[mainstars['Target'] == zone]
RA_HMS = str(sel['RA'][0]).strip()
DEC_DMS = str(sel['Dec'][0]).strip()
RADIUS_DEG = 0.035          # cone search radius in degrees (~2.1 arcmin)
pruebas = '/Users/amartinez/Desktop/Projects/SOMA_HST_pm/pruebas/'
OUTPUT_FILE = pruebas  + f"{zone}_2MASS.csv"

TAP_SYNC_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
# In the IRSA TAP schema, "fp_2mass" is the SCHEMA and "fp_psc" is the
# table (2MASS All-Sky Point Source Catalog). Using "fp_2mass" as the
# table gives "unknown table: fp_2mass".
TABLE = "fp_2mass.fp_psc"   # fully qualified; plain "fp_psc" also works

# Only keep sources with useful photometry (ph_qual JHKs all in {A,B,C,D}).
# Set to False to retrieve every source in the cone unfiltered.
APPLY_QUALITY_FILTER = True

ADQL_TEMPLATE = """
SELECT ra, dec, designation,
       j_m, h_m, k_m,
       j_msigcom, h_msigcom, k_msigcom,
       j_m_stdap, h_m_stdap, k_m_stdap,
       ph_qual, rd_flg, bl_flg, cc_flg
FROM {table}
WHERE CONTAINS(POINT('ICRS', ra, dec),
               CIRCLE('ICRS', {ra}, {dec}, {radius})) = 1
"""


def parse_center():
    """Return the search centre in degrees, from CLI args or defaults."""
    if len(sys.argv) >= 3:
        ra, dec = float(sys.argv[1]), float(sys.argv[2])
        print(f"Using CLI centre: RA = {ra:.6f} deg, Dec = {dec:.6f} deg")
        return ra, dec
    coord = SkyCoord(RA_HMS, DEC_DMS, unit=(u.hourangle, u.deg), frame="icrs")
    print(f"Using default centre: RA = {RA_HMS}, Dec = {DEC_DMS} "
          f"({coord.ra.deg:.6f} deg, {coord.dec.deg:.6f} deg)")
    return coord.ra.deg, coord.dec.deg


def main():
    ra_deg, dec_deg = parse_center()

    adql = ADQL_TEMPLATE.format(
        table=TABLE, ra=ra_deg, dec=dec_deg, radius=RADIUS_DEG
    )
    params = {
        "request": "doQuery",
        "lang": "ADQL",
        "format": "csv",
        "QUERY": adql,
    }

    print(f"Querying IRSA TAP ({TAP_SYNC_URL}), table {TABLE}, "
          f"radius = {RADIUS_DEG} deg ...")
    try:
        response = requests.post(TAP_SYNC_URL, data=params, timeout=120)
        response.raise_for_status()
    except requests.RequestException as exc:
        raise RuntimeError(f"IRSA TAP request failed: {exc}") from exc

    # Guard against IRSA returning an error document with HTTP 200
    head = response.text[:500].lstrip().lower()
    first_line = head.splitlines()[0] if head else ""
    if head.startswith("<?xml") or "error" in first_line:
        raise RuntimeError(
            "IRSA TAP returned an error document:\n" + response.text[:2000]
        )

    # Parse the CSV payload into an astropy Table.
    # NOTE: the fast C parser requires a BYTES stream (BytesIO), not a text
    # stream (StringIO); a text stream raises
    # "TypeError: read() should return bytes".
    table = Table.read(io.BytesIO(response.content), format="csv")
    print(f"Retrieved {len(table)} sources.")

    if len(table) == 0:
        print("No sources returned. Check the coordinates, the table name "
              f"({TABLE}) and that IRSA is reachable from your network.")
        return

    if APPLY_QUALITY_FILTER:
        import numpy as np
        q = np.char.strip(np.asarray(table["ph_qual"], dtype=str))
        # Keep rows whose J, H and Ks quality flags are all in {A, B, C, D}
        ok = np.array([len(qq) >= 3 and all(c in "ABCD" for c in qq[:3])
                       for qq in q])
        n_before = len(table)
        table = table[ok]
        print(f"Quality filter: kept {len(table)} of {n_before} sources.")

    if len(table) == 0:
        print("All sources removed by the quality filter. "
              "Set APPLY_QUALITY_FILTER = False to keep everything.")
        return

    table.write(OUTPUT_FILE, format="csv", overwrite=True)
    print(f"Saved to {OUTPUT_FILE}")

    # Quick look at the five brightest non-saturated sources
    import numpy as np
    jm = np.asarray(table["j_m"], dtype=float)
    good = table[jm >= 8.5]          # exclude the saturated brightness range
    if len(good) > 0:
        jm_good = np.asarray(good["j_m"], dtype=float)
        brightest = good[np.argsort(jm_good)[:5]]
        print("\nFive brightest non-saturated sources:")
        for row in brightest:
            print(f"  {row['designation']}  J={row['j_m']:.3f}  "
                  f"H={row['h_m']:.3f}  Ks={row['k_m']:.3f}  "
                  f"(ph_qual: {str(row['ph_qual']).strip()})")


if __name__ == "__main__":
    main()