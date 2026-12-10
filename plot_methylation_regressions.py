
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import linregress
from adjustText import adjust_text

# ----------------------------
# Data
# ----------------------------
data = {
    "Species": [
        "Paris thibetica",
        "Pseudotrillium rivale",
        "Trillium ovatum",
        "Xerophyllum tenax"
    ],
    "Identity": [93.4562201, 93.15789235, 93.11235395, 96.0465736],
    "Methylation": [77.7, 77.0, 70.1, 83.1],
    "GenomeSize": [53.38, 26.9, 51.83, 2.89]
}

df = pd.DataFrame(data)

# ----------------------------
# Style (Nature-like)
# ----------------------------
sns.set(style="white")
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.linewidth": 1,
    "axes.spines.top": False,
    "axes.spines.right": False
})

fig, axes = plt.subplots(1, 2, figsize=(8, 4))

# ----------------------------
# Function to plot regression
# ----------------------------

def make_plot(ax, x, y, xlabel, ylabel, panel_label):    # Regression stats
    slope, intercept, r_value, p_value, std_err = linregress(df[x], df[y])

    # Plot
    sns.regplot(
        data=df,
        x=x,
        y=y,
        ax=ax,
        ci=None,
        scatter_kws={"s": 60, "color": "black"},
        line_kws={"color": "black", "lw": 1.5}
    )

    # Labels
    texts = []
    for i in range(len(df)):
        txt = ax.text(
            df[x][i],
            df[y][i],
            df["Species"][i],
            fontsize=8,
            fontstyle="italic"
        )
        texts.append(txt)

    # Axis labels

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)


    # Panel label
    ax.set_title(panel_label, loc="left", fontweight="bold")

    # ✅ Different position depending on panel
    if panel_label == "A":
        ax.text(
            0.05, 0.95,
            f"$R^2 = {r_value**2:.2f}$\n$p = {p_value:.3f}$",
            transform=ax.transAxes,
            verticalalignment='top',
            fontsize=9
        )
    else:  # Panel B
        ax.text(
            0.05, 0.05,
            f"$R^2 = {r_value**2:.2f}$\n$p = {p_value:.3f}$",
            transform=ax.transAxes,
            verticalalignment='bottom',
            fontsize=9
        )
    # Adjust text to avoid overlap
    adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle='-', color='gray', lw=0.5))

# ----------------------------
# Plot A
# ----------------------------


make_plot(
    axes[0],
    x="Methylation",
    y="Identity",
    xlabel="Total methylation (%)",
    ylabel="Identity (%)",
    panel_label="A"
)



# ----------------------------
# Plot B
# ----------------------------


make_plot(
    axes[1],
    x="Methylation",
    y="GenomeSize",
    xlabel="Total methylation (%)",
    ylabel="Genome size (Gbp / 1C)",
    panel_label="B"
)


# ----------------------------
# Layout & Save
# ----------------------------
plt.tight_layout()

# High-quality PDF (vector format)
plt.savefig("figure_regressions_final.pdf", format="pdf", bbox_inches="tight")

plt.show()
