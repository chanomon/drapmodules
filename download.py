import pandas as pd
import requests
import re
from datetime import datetime

BASE_URL = "https://umbra.nascom.nasa.gov/goes/eventlists/goes_event_listings/"

YEARS = range(1975, 2026)  

pattern = re.compile(
    r"^\s*(\d{1,2}-[A-Za-z]{3}-\d{4})\s+"  # fecha tipo 1-Jan-2025
    r"(\d{2}:\d{2})\s+"                     # inicio
    r"(\d{2}:\d{2})\s+"                     # peak
    r"(\d{2}:\d{2})\s+"                     # end
    r"([A-Z]\d+\.\d)\s+"                    # clase (C, M, X)
)

records = []
all_unmatched_lines = []

for year in YEARS:
    url = f"{BASE_URL}goes_xray_event_list_{year}.txt"
    print(f"📥 Descargando {url} ...")
    try:
        response = requests.get(url)
        response.raise_for_status()
    except Exception as e:
        print(f"⚠️ No se pudo descargar {url}: {e}")
        continue

    total_lines = 0
    matched_lines = 0
    unmatched_lines = 0

    for line in response.text.splitlines():
        if not line.strip():
            continue
        total_lines += 1
        match = pattern.match(line)
        if match:
            matched_lines += 1
            date_str, start, peak, end, flare_class = match.groups()
            # Parsear fecha a datetime
            date_dt = datetime.strptime(date_str, "%d-%b-%Y")
            records.append({
                "Date": date_dt,
                "Start": start,
                "Peak": peak,
                "End Time": end,
                "Class": flare_class,
            })
        else:
            unmatched_lines += 1
            all_unmatched_lines.append(line.strip())

    print(f"📊 {year}: total={total_lines}, match={matched_lines}, no_match={unmatched_lines}")

if all_unmatched_lines:
    with open("unmatched_lines_1975_2025.txt","w") as f:
        for l in all_unmatched_lines:
            f.write(l+"\n")
    print(f"⚠️ {len(all_unmatched_lines)} líneas no coincidieron, guardadas en un txt")

df = pd.DataFrame(records)

df.to_csv("goes_xray_flares_1975_2025.csv", index=False)
print("✅ Archivo guardado como goes_xray_flares_1975_2025.csv")
print(df.head())

