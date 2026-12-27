"""make_figure.py: figure of the pull request from the eigenvalues, the diagonalisations and the CP2K timings in this folder"""
import glob, re, os, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
from matplotlib import font_manager; [font_manager.fontManager.addfont(f) for f in glob.glob(os.path.expanduser("~/fonts_liberation/**/*.ttf"), recursive=True)]
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 9})
eV = 27.211386; names = ["current CP2K master", "this pull request"]; col = ["#c0392b", "#1f5fa8"]
solves_per_run = 89  # the shortest of the 24 runs of 420 s has 89 diagonalisations; the first 89 of every run are counted
def solves(d):
    runs = [open(f).read() for f in sorted(glob.glob(f"cp2k_runs/spread_trials/{d}/*.log"))]
    return solves_per_run * len(runs), sum(int(t) < solves_per_run for r in runs for t in re.findall(r"^  .* trial (\d+) INFO", r, re.M))
def seconds(version):
    return [float([l for l in open(f, errors="replace") if l.startswith(" make_full_all")][0].split()[-1]) for f in sorted(glob.glob(f"cp2k_runs/timing/{version}_*/out"))]
fig = plt.figure(figsize=(6.5, 5.2)); grid = fig.add_gridspec(2, 2, height_ratios=[1.25, 1]); ax = [fig.add_subplot(grid[0, :]), fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])]
occupied = 256
ax[0].axvspan(0, occupied, color="#f3ead7", zorder=0)
for f, c, n, s in zip(["eigenvalues_master_hartree.txt", "eigenvalues_pull_request_hartree.txt"], col, names, ["-", "--"]):
    w = np.loadtxt(f) * eV; ax[0].plot(np.arange(1, 401), w[:400], s, color=c, label=n, lw=1.8)
ax[0].text(occupied / 2, 420, "256 occupied orbitals:\nmoved down on purpose, only for the diagonalisation", ha="center", va="center")
ax[0].text((occupied + 400) / 2, 420, "unoccupied orbitals:\nnot moved", ha="center", va="center")
ax[0].text(140, -1750, "each at its own temporary energy", color=col[1], ha="right", va="center"); ax[0].text(245, -2570, "all at the same temporary energy", color=col[0], ha="right", va="center")
ax[0].set(xlabel="number of the orbital, sorted by eigenvalue", ylabel="eigenvalue (eV)", xlim=(0, 400), ylim=(-3000, 1000)); ax[0].xaxis.set_major_locator(MultipleLocator(50)); ax[0].yaxis.set_major_locator(MultipleLocator(1000))
ax[0].legend(loc="lower right", frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1)
s = [solves("one_level"), solves("distinct_levels")]; print(s)
ax[1].bar([0, 1], [b for a, b in s], color=col, width=0.6); ax[1].set(ylabel="failed diagonalisations", ylim=(0, 50)); ax[1].yaxis.set_major_locator(MultipleLocator(10))
for i, (a, b) in enumerate(s): ax[1].text(i, b + 1, f"{b} of {a}", ha="center")
runs = [seconds("master"), seconds("pr")]; t = [np.mean(r) for r in runs]; print(t, [len(r) for r in runs])
ax[2].bar([0, 1], t, color=col, width=0.6); ax[2].set(ylabel="time of make_full_all (s)", ylim=(0, 10)); ax[2].yaxis.set_major_locator(MultipleLocator(2))
for i, b in enumerate(t): ax[2].plot(np.linspace(i - 0.2, i + 0.2, len(runs[i])), runs[i], "o", color="black", ms=2.5); ax[2].text(i, max(runs[i]) + 0.2, f"{b:.1f} s", ha="center")
for a in ax[1:]: a.set_xticks([0, 1], ["current\nmaster", "this pull\nrequest"])
for a, l in zip(ax, "abc"): a.set_xlim(-0.6, 1.6) if a is not ax[0] else None; a.grid(True, color="0.85", linewidth=0.5); a.set_axisbelow(True); a.text(0.01 if a is ax[0] else 0.02, 0.97, f"({l})", transform=a.transAxes, va="top")
fig.tight_layout(); fig.savefig("figure.png", dpi=200)
