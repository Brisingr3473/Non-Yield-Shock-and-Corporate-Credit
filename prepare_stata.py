"""Decode the original input formats and construct dated windows. No R required."""
import csv
import json
import math
import re
from datetime import date, datetime
from pathlib import Path
from zipfile import ZipFile
from zoneinfo import ZoneInfo

inputs = Path("inputs")
results = Path("stata_results")


def read_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def number(value):
    return float(value) if value not in (None, "", ".", "NA", "NaN") else None


def date_key(row):
    value = row.get("observation_date", row.get("date", ""))
    return date.fromisoformat(value)


series = {}
for archive in ("FRED_DAAA_DBAA_VIXCLS.zip", "FRED_timing.zip"):
    with ZipFile(inputs / archive) as zipped:
        for name in zipped.namelist():
            if not name.startswith("daily") or not name.endswith(".csv"):
                continue
            for row in csv.DictReader(zipped.read(name).decode("utf-8-sig").splitlines()):
                series.setdefault(date_key(row), {}).update(
                    {k.lower(): number(v) for k, v in row.items() if k != "observation_date"}
                )

for name in ("FRED_grades.csv", "fx_check.csv"):
    path = inputs / name
    if path.exists():
        for row in read_rows(path):
            series.setdefault(date_key(row), {}).update(
                {k.lower(): number(v) for k, v in row.items() if k != "observation_date"}
            )

raw = json.loads((inputs / "GSPC.json").read_text())["chart"]["result"][0]
assert raw["meta"]["symbol"] == "^GSPC"
stock = {
    datetime.fromtimestamp(t, ZoneInfo("America/New_York")).date(): 100 * math.log(close)
    for t, close in zip(raw["timestamp"], raw["indicators"]["quote"][0]["close"])
    if close is not None
}
stock_days = sorted(stock)
prior_stock = dict(zip(stock_days[1:], stock_days))
oas = {}
for row in read_rows(inputs / "BAMLC0A0CM.csv"):
    day, value = date_key(row), number(row["BAMLC0A0CM"])
    if day.weekday() < 5 and value is not None:
        oas[day] = value
days = sorted(oas)
events = {date_key(row) for row in read_rows(results / "event_audit.csv")}
releases = set()
for name in ("CPI_release_dates.txt", "release_46.txt", "release_50.txt", "release_53.txt"):
    releases.update(date.fromisoformat(x) for x in re.findall(
        r"^\d{4}-\d\d-\d\d$", (inputs / name).read_text().replace("\r", ""), re.M
    ))


def level(day, key):
    if key == "stock":
        return stock.get(day)
    if key == "log":
        return 100 * math.log(oas[day])
    if key == "bp":
        return 100 * oas[day]
    data = series.get(day, {})
    if key == "fx":
        quotes = [data.get(k) for k in ("dexjpus", "dexcaus", "dexuseu", "dexusuk")]
        if all(q is not None for q in quotes):
            return 25 * sum(sign * math.log(q) for sign, q in zip((1, 1, -1, -1), quotes))
        return None
    value = data.get(key)
    return value if key in ("vixcls", "sp500") or value is None else 100 * value


def change(a, b, key):
    x, y = level(a, key), level(b, key)
    if x is not None and y is not None:
        if key == "sp500":
            return 100 * math.log(y / x)
        return y - x


rows = []
for i in range(1, len(days) - 1):
    p, t, n = days[i - 1:i + 2]
    row = dict(date=t, prev=p, after=n, initial=100 * oas[p],
               ordinary=int((n - p).days == 2 and not ({p, t, n} & events)),
               release=int(n in releases), vixprior=level(p, "vixcls"),
               overlap_oas=level(t, "bamlc0a0cm"))
    for key in ("bp", "log", "stock", "sp500", "vixcls", "fx", "daaa", "dbaa",
                "dgs2", "dgs10", "bamlc0a1caaa", "bamlc0a4cbbb"):
        row[key + "0"] = change(p, t, key)
        row[key + "1"] = change(t, n, key)
    for key in ("stock", "fx"):
        row[key + "lag"] = change(prior_stock[p], p, key) if p in prior_stock else None
    good = i + 5 < len(days) and not (set(days[i + 1:i + 6]) & events)
    for h in range(6):
        for key in ("bp", "log"):
            row[f"h{h}{key}"] = change(p, days[i + h], key) if good else None
    rows.append(row)
with (results / "dated_windows.csv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows({key: "." if value is None else value for key, value in row.items()}
                     for row in rows)
