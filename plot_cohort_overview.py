from pathlib import Path
import matplotlib.pyplot as plt

out_dir = Path(r"C:\Users\minar\OneDrive\Desktop\30daysofpython\gut microbiome analysis_")
out_dir.mkdir(parents=True, exist_ok=True)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5), dpi=300)

# Panel A: Detailed diagnosis grouped by DiseaseState (n = 490)
groups = ["H\n(n=172)", "nonCRC\n(n=198)", "CRC\n(n=120)"]
normal = [122, 0, 0]
high_risk = [50, 0, 0]
adenoma = [0, 89, 0]
adv_adenoma = [0, 109, 0]
cancer = [0, 0, 120]

x = range(len(groups))
ax1.bar(x, normal, label="Normal (122)")
ax1.bar(x, high_risk, bottom=normal, label="High Risk Normal (50)")
ax1.bar(x, adenoma, label="Adenoma (89)")
ax1.bar(x, adv_adenoma, bottom=adenoma, label="adv Adenoma (109)")
ax1.bar(x, cancer, label="Cancer (120)")

ax1.set_xticks(list(x))
ax1.set_xticklabels(groups)
ax1.set_ylabel("Number of Samples")
ax1.set_title("A. Full Cohort Breakdown (n = 490)")
ax1.set_ylim(0, 225)
ax1.legend(loc="upper right", fontsize=8, frameon=True)

# Panel B: Complete-case beta-diversity cohort (n = 488)
cc_groups = ["H\n(n=172)", "nonCRC\n(n=197)", "CRC\n(n=119)"]
cc_counts = [172, 197, 119]
ax2.bar(cc_groups, cc_counts)
for i, v in enumerate(cc_counts):
    ax2.text(i, v + 4, str(v), ha="center", va="bottom", fontsize=9)

ax2.set_ylabel("Number of Samples")
ax2.set_title("B. Complete-Case Beta Cohort (n = 488)")
ax2.set_ylim(0, 225)

plt.suptitle("CRC Baxter Microbiome Cohort Overview", fontsize=12, fontweight="bold")
plt.tight_layout()
save_path = out_dir / "fig1_cohort_overview.png"
plt.savefig(save_path, dpi=300)
print("Saved:", save_path)
```[cite: 1]
