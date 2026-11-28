import csv, sys
tags = sys.argv[1:]
tabs = {t: list(csv.DictReader(open(f'fixed_plate_scorecard_{t}.csv', encoding='utf-8-sig'))) for t in tags}
print(f"{'test':4} {'quantity':78} {'publ.':>6} " + " ".join(f"{t:>11}" for t in tags))
for i, r in enumerate(tabs[tags[0]]):
    if r['test'] == '8':
        continue
    print(f"{r['test']:4} {r['quantity'][:78]:78} {float(r['published']):6.3f} " + " ".join(f"{float(tabs[t][i]['model']):11.3f}" for t in tags))
