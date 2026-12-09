#%%
import re
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform

# 1. Ler o arquivo .out do FastANI
arquivo_out = "./fastani.out"
colunas = ["query", "ref", "ani", "mapped", "total"]
df = pd.read_csv(arquivo_out, sep="\t", names=colunas)


# 2. Limpar nomes das amostras
def limpar_nome(caminho: str) -> str:
    match_spades = re.search(r"result_([^/]+)", caminho)
    if match_spades:
        return f"Scheffersomyces_{match_spades.group(1)}"

    pasta = caminho.split("/")[-2] if "/" in caminho else caminho
    nome = re.sub(r"_GC[AF]_\d+\.\d+$", "", pasta)
    nome = re.sub(r"_CBS_\d+$", "", nome)
    nome = re.sub(r"_NRRL_.*$", "", nome)
    return nome


df["query_nome"] = df["query"].apply(limpar_nome)
df["ref_nome"] = df["ref"].apply(limpar_nome)
amostras = sorted(set(df["query_nome"]).union(set(df["ref_nome"])))

# 3. Construir matriz simétrica de ANI
matriz = pd.DataFrame(np.nan, index=amostras, columns=amostras, dtype=float)
for _, linha in df.iterrows():
    q, r, val = linha["query_nome"], linha["ref_nome"], linha["ani"]
    matriz.loc[q, r] = val
    if pd.isna(matriz.loc[r, q]):
        matriz.loc[r, q] = val

matriz_sim = (matriz + matriz.T) / 2.0
np.fill_diagonal(matriz_sim.values, 100.0)

# 4. Ordenar amostras por agrupamento hierárquico
sim_para_cluster = matriz_sim.fillna(70.0)
distancia = np.clip(100.0 - sim_para_cluster.values, 0, None)
np.fill_diagonal(distancia, 0.0)

ligacao = linkage(squareform(distancia, checks=False), method="average")
dendro_info = dendrogram(ligacao, labels=amostras, no_plot=True)
ordem = [amostras[idx] for idx in dendro_info["leaves"]]

mat_ord = matriz_sim.loc[ordem, ordem]
n = len(ordem)

# 5. Criar figura quadrada com linhas pontilhadas ligando nomes às linhas e colunas
fig, ax = plt.subplots(figsize=(16, 15), dpi=300)

cmap = sns.color_palette("Spectral_r", as_cmap=True)
sns.heatmap(
    mat_ord,
    ax=ax,
    cmap=cmap,
    vmin=75,
    vmax=100,
    annot=True,
    fmt=".2f",
    annot_kws={"size": 8.5, "color": "#111111"},
    linewidths=0.6,
    linecolor="#CCCCCC",
    cbar_kws={"shrink": 0.65, "ticks": np.arange(75, 105, 5), "label": "ANI (%)"},
    square=True,
)

# Mesma ordem nos eixos vertical (esquerda) e horizontal (topo)
ax.set_yticks(np.arange(n) + 0.5)
ax.set_yticklabels(ordem, rotation=0, ha="right", va="center", fontsize=10.5)

ax.xaxis.tick_top()
ax.set_xticks(np.arange(n) + 0.5)
ax.set_xticklabels(ordem, rotation=45, ha="left", va="bottom", fontsize=10.5)
ax.tick_params(axis="both", length=0, pad=6)

# Linhas pontilhadas ligando cada nome à sua linha (horizontal) e coluna (vertical)
for idx in range(n):
    pos = idx + 0.5
    # Linha pontilhada horizontal (esquerda -> matriz)
    ax.plot(
        [-0.35, 0.0],
        [pos, pos],
        linestyle=":",
        linewidth=1.1,
        color="#555555",
        clip_on=False,
    )
    # Linha pontilhada vertical (topo -> matriz)
    ax.plot(
        [pos, pos],
        [-0.35, 0.0],
        linestyle=":",
        linewidth=1.1,
        color="#555555",
        clip_on=False,
    )

plt.savefig("heatmap_quadrado.png", dpi=300, bbox_inches="tight")
plt.show()