import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.mixture import GaussianMixture
import joblib  


csv_path = "/path/00_2017_coordinates_wm_MOTparcels_2_names.csv"   
out_prefix = "wm_gmm_tryagain"                                    


df = pd.read_csv(csv_path)


coord_cols = ["X", "Y", "Z"]
out_prefix = "wm_gmm_final"        # all outputs prefixed with this
RANDOM_STATE = 12345             # seed!
K_MIN, K_MAX = 1, 25             # search range 
N_INIT = 10                      
MAX_ITER = 500

coords = df[coord_cols].to_numpy()
N, D = coords.shape
print(f"Loaded {N} points in {D}D from {csv_path}")

df[["X","Y","Z"]].std()

#  Model selection by BIC 
Ks   = list(range(K_MIN, K_MAX + 1))
bics = []
gmms = []


for k in Ks:
    gmm_k = GaussianMixture(
        n_components=k,
        covariance_type="full",
        random_state=RANDOM_STATE,
        n_init=N_INIT,
        max_iter=MAX_ITER,
        reg_covar=1e-6,   
        tol=1e-4
    )
    gmm_k.fit(coords)
    gmms.append(gmm_k)
    bic_k = gmm_k.bic(coords)
    bics.append(bic_k)
    print(f"K={k:2d}  BIC={bic_k:,.1f}")

# Pick best K
best_idx = int(np.argmin(bics))
best_K = Ks[best_idx]
best_gmm = gmms[best_idx]
print(f"\nBest K by BIC: {best_K}")

#Save the fitted GMM model 
joblib.dump(best_gmm, model_path)
print(f"Saved fitted GMM model to {model_path}")


#  Plot BIC curve 
plt.figure(figsize=(7,4.5))
plt.plot(Ks, bics, marker="o")
plt.xlabel("Number of components (K)")
plt.ylabel("BIC (lower is better)")
plt.title("GMM model selection by BIC")
plt.tight_layout()
plt.savefig(f"{out_prefix}_bic_curve.png", dpi=200)
plt.close()

# Density + soft memberships
# log p(x) under the mixture:
log_density = best_gmm.score_samples(coords)
density = np.exp(log_density)

# graded participation in each component (rows sum to 1)
resp = best_gmm.predict_proba(coords) 

# Attach to dataframe
df["log_density_gmm"] = log_density
df["density_gmm"] = density
for j in range(best_K):
    df[f"gmm_comp{j+1}_prob"] = resp[:, j]

# Save outputs
out_csv = f"{out_prefix}_soft_assignments.csv"
df.to_csv(out_csv, index=False)
print(f"Saved per-point outputs to {out_csv}")

# 3D scatter colored by log-density 

fig = plt.figure(figsize=(7,6))
ax = fig.add_subplot(111, projection="3d")
sc = ax.scatter(
    coords[:,0], coords[:,1], coords[:,2],
    c=log_density, s=14
)
cb = fig.colorbar(sc, ax=ax, shrink=0.7)
cb.set_label("log density (GMM)")
ax.set_xlabel(coord_cols[0]); ax.set_ylabel(coord_cols[1]); ax.set_zlabel(coord_cols[2])
ax.set_title(f"White-matter morphospace density (GMM, K={best_K})")
plt.tight_layout()
plt.savefig(f"{out_prefix}_density_scatter.png", dpi=200)
plt.close()

print("Saved:")
print(f"  - {out_prefix}_bic_curve.png")
print(f"  - {out_prefix}_density_scatter.png")
