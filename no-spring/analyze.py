#!/usr/bin/env python3
"""Analyze the final three cycles of the 20-period frequency scan."""

from pathlib import Path
import csv

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree


HERE = Path(__file__).resolve().parent
CUTOFF = 0.15


def frames(path):
    with path.open() as source:
        while source.readline():
            step = int(source.readline())
            source.readline()
            count = int(source.readline())
            source.readline()
            bounds = np.array([list(map(float, source.readline().split()[:2])) for _ in range(3)])
            columns = source.readline().split()[2:]
            data = np.array([list(map(float, source.readline().split())) for _ in range(count)])
            yield step, bounds[:2], data[:, [columns.index("x"), columns.index("y")]]


def cluster_stats(points, bounds):
    lengths = bounds[:, 1] - bounds[:, 0]
    wrapped = (points - bounds[:, 0]) % lengths
    tree = cKDTree(wrapped, boxsize=lengths)
    parent = np.arange(len(points))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in tree.query_pairs(CUTOFF):
        ri, rj = root(i), root(j)
        if ri != rj:
            parent[ri] = rj
    roots = np.array([root(i) for i in range(len(points))])
    sizes = np.unique(roots, return_counts=True)[1]
    chains = sizes[sizes >= 2]
    nearest = tree.query(wrapped, k=2)[0][:, 1]
    return (
        len(chains), len(points) / len(sizes),
        float(chains.mean()) if len(chains) else 0.0,
        int(sizes.max()), float(chains.sum() / len(points)), float(nearest.min()),
    )


rows = []
for case in sorted(HERE.glob("Omega_*"), key=lambda p: float(p.name[6:])):
    omega = float(case.name[6:])
    all_stats = []
    final_atoms = 0
    for _, bounds, points in frames(case / "trajectory.dump"):
        all_stats.append(cluster_stats(points, bounds))
        final_atoms = len(points)
    late = np.asarray(all_stats[-300:])
    rows.append({
        "Omega": omega,
        "simulated_cycles": 20,
        "final_atoms": final_atoms,
        "minimum_separation": min(row[5] for row in all_stats),
        "mean_chain_count_last_3_cycles": late[:, 0].mean(),
        "chain_count_temporal_std": late[:, 0].std(),
        "mean_cluster_length_including_monomers": late[:, 1].mean(),
        "mean_nontrivial_chain_length": late[:, 2].mean(),
        "maximum_cluster_length": int(late[:, 3].max()),
        "mean_fraction_in_chains": late[:, 4].mean(),
    })

with (HERE / "chain_summary.csv").open("w", newline="") as output:
    writer = csv.DictWriter(output, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)

omega = [row["Omega"] for row in rows]
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
axes[0].errorbar(
    omega, [row["mean_chain_count_last_3_cycles"] for row in rows],
    yerr=[row["chain_count_temporal_std"] for row in rows], fmt="o-", capsize=3,
)
axes[0].set(xscale="log", xlabel=r"angular frequency $\Omega$", ylabel="contact-chain count",
            title="Mean and temporal SD over final 3 cycles")
axes[1].plot(omega, [row["mean_cluster_length_including_monomers"] for row in rows], "o-", label="monomers included")
axes[1].plot(omega, [row["mean_nontrivial_chain_length"] for row in rows], "s-", label="contact clusters only")
axes[1].set(xscale="log", xlabel=r"angular frequency $\Omega$", ylabel="mean cluster length",
            title="Final 3-cycle quasi-steady window")
axes[1].legend(fontsize=8)
for axis in axes:
    axis.grid(alpha=0.25)
fig.suptitle(r"20-cycle scan: $d=0.1$, $K=4\times10^6$, $dt=5\times10^{-6}$")
fig.tight_layout()
fig.savefig(HERE / "chain_scan_20_cycles.png", dpi=220)

print((HERE / "chain_summary.csv").read_text())
