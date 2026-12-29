import pyVIA.core as via


def reconstruct_trajectory(ref):
    """Bundle VIA paths on the reference UMAP using the RNA settings."""
    model = via.VIA(
        ref.obsm["X_pca"][:, :30], true_label=ref.obs["celltype"].tolist(),
        root_user=["neuroepithelial"], dataset="wt", random_seed=42,
        knn=20, memory=80, preserve_disconnected=False,
        edgepruning_clustering_resolution=0.15,
        edgepruning_clustering_resolution_local=1,
        cluster_graph_pruning=0.15, neighboring_terminal_states_threshold=4,
        too_big_factor=0.3,
    )
    model.run_VIA()
    model.embedding = ref.obsm["X_umap"]
    model.hammerbundle_milestone_dict = via.make_edgebundle_milestone(
        via_object=model, n_milestones=150, decay=0.6, initial_bandwidth=0.2,
        global_visual_pruning=0.2, sc_labels_numeric=ref.obs["stage_numeric"].tolist(),
    )
    return model
