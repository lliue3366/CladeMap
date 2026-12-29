import matplotlib.pyplot as plt


def plot_map(regions, query=None):
    """Show the clades in the original reference frame."""
    fig, ax = plt.subplots(figsize=(8, 7))
    if query is not None:
        ax.scatter(*query.obsm["X_umap"].T, s=0.25, color="slategray", alpha=0.3)
    for name, shape in regions.items():
        for polygon in getattr(shape, "geoms", [shape]):
            ax.plot(*polygon.exterior.xy, label=name)
    ax.set_aspect("equal")
    ax.legend(frameon=False)
    ax.axis("off")
    return fig
