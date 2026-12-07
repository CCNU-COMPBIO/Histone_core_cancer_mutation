import pandas as pd
import scipy.stats as stats

excel_file = "3afa.xlsx"
sheet_names = ["H2A", "H2B", "H3", "H4"]

total_a = 0
total_b = 0
total_c = 0
total_d = 0

# Do not apply numeric formatting to inf/nan
def fmt_or(x):
    if x != x:
        return "n/a"
    if x in (float('inf'), float('-inf')):
        return "inf"
    return f"{x:.4f}"

print(f"{'Histone':<10} | {'a':<5} {'b':<5} {'c':<5} {'d':<5} | {'OR':<8} | {'95% CI':<16} | {'P-value'}")
print("-" * 75)

for sheet in sheet_names:
    try:
        df = pd.read_excel(excel_file, sheet_name=sheet)
        df.fillna(0, inplace=True)

        is_hotspot = (df['frequency'] >= 8)
        non_hotspot = (df['frequency'] > 0) & (df['frequency'] < 8)
        is_binding = (abs(df['GeoStab']) >= 2.0)

        a = len(df[is_hotspot & is_binding])
        b = len(df[is_hotspot & ~is_binding])
        c = len(df[non_hotspot & is_binding])
        d = len(df[non_hotspot & ~is_binding])

        total_a += a
        total_b += b
        total_c += c
        total_d += d

        res = stats.contingency.odds_ratio([[a, b], [c, d]], kind='conditional')
        odds_ratio = res.statistic
        ci_low, ci_high = res.confidence_interval(confidence_level=0.95)
        p_value = stats.fisher_exact([[a, b], [c, d]])[1]

        ci_txt = "n/a" if ci_low != ci_low else f"[{ci_low:.3f}, {ci_high:.3f}]"

        print(f"{sheet:<10} | {a:<5} {b:<5} {c:<5} {d:<5} | {fmt_or(odds_ratio):<12} | {ci_txt:<16} | {p_value:.4e}")

    except Exception as e:
        print(f"Error processing sheet {sheet}: {e}")

print("-" * 75)

res_all = stats.contingency.odds_ratio([[total_a, total_b], [total_c, total_d]], kind='conditional')
combined_odds_ratio = res_all.statistic
ci_low_all, ci_high_all = res_all.confidence_interval(confidence_level=0.95)
combined_p_value = stats.fisher_exact([[total_a, total_b], [total_c, total_d]])[1]

ci_txt_all = "n/a" if ci_low_all != ci_low_all else f"[{ci_low_all:.3f}, {ci_high_all:.3f}]"

print(f"{'COMBINED':<10} | {total_a:<5} {total_b:<5} {total_c:<5} {total_d:<5} | {fmt_or(combined_odds_ratio):<12} | {ci_txt_all:<16} | {combined_p_value:.4e}")

print("\nResult summary:")
print(f"a (Hotspot & Binding):     {total_a}")
print(f"b (Hotspot & Non-binding): {total_b}")
print(f"c (Non-hotspot & Binding): {total_c}")
print(f"d (Non-hotspot & Non-binding): {total_d}")
print(f"Total Ratio (Odds Ratio): {fmt_or(combined_odds_ratio)} [{ci_low_all:.3f}, {ci_high_all:.3f}]")
print(f"Total P-value: {combined_p_value:.4e}")

if combined_p_value < 0.05:
    print("Conclusion: P-value < 0.05, indicating a significant association between mutation hotspots and binding interfaces.")
else:
    print("Conclusion: P-value >= 0.05, no significant association found between mutation hotspots and binding interfaces.")
