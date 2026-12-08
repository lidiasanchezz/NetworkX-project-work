
import networkx as nx

# 1.1 Estructuras
ppi_graph = nx.Graph()      
edges_by_tissue = {}        
import random
random.seed(42)
with open("PPT-Ohmnet_tissues-combined.edgelist") as f:
    for line in f:
        if line.startswith("#") or line.strip() == "":
            continue
        protein_a, protein_b, tissue = line.strip().split("\t")
        ppi_graph.add_edge(protein_a, protein_b)
    
        if tissue not in edges_by_tissue:
            edges_by_tissue[tissue] = []
        edges_by_tissue[tissue].append((protein_a, protein_b))


#Getting the biggest component, the one with 4488 proteins
largest_component = max(nx.connected_components(ppi_graph), key=len)
ppi_graph = ppi_graph.subgraph(largest_component).copy()

protein_degree = dict(ppi_graph.degree())  # number of interactions of each protein
top_hubs = sorted(protein_degree, key=protein_degree.get, reverse=True)[:3] #top 3 hubs
intermediate_prots=[] #get only 
for protein in protein_degree:
        if 20 <= protein_degree[protein] <= 50:
              intermediate_prots.append(protein)
chosen_intermediate = random.sample(intermediate_prots, 3)
peripheral_proteins = [p for p in protein_degree if protein_degree[p] == 1]
chosen_peripheral = random.sample(peripheral_proteins, 3)    

#BFS algorithm
from collections import deque

def bfs_layers(graph, source):
    """BFS desde 'source'. Devuelve un diccionario: proteína -> distancia (capa)."""
    distances = {source: 0}      # la proteína de partida está en la capa 0
    queue = deque([source])      # cola de proteínas pendientes de explorar

    while queue:                             # mientras queden proteínas en la cola
        current = queue.popleft()            # sacar la PRIMERA (FIFO)
        for neighbor in graph.neighbors(current):
            if neighbor not in distances:    # si no la hemos visitado aún
                distances[neighbor] = distances[current] + 1   # una capa más
                queue.append(neighbor)       # meterla al FINAL de la cola
    return distances

start_proteins = {
    "hub": top_hubs,
    "intermediate": chosen_intermediate,
    "peripheral": chosen_peripheral,
}


bfs_results = {}  
for group in start_proteins:
    for protein in start_proteins[group]:
        bfs_results[protein] = bfs_layers(ppi_graph, protein)
        print(group, protein, "| proteins reached:", len(bfs_results[protein]))


from collections import Counter

total_proteins = ppi_graph.number_of_nodes()   # 4488

layer_sizes = {}         # proteína -> {capa: nº de proteínas}
cumulative_percent = {}  # proteína -> lista de % acumulado tras cada paso

for protein in bfs_results:
    distances = bfs_results[protein]

    counts = Counter(distances.values())
    layer_sizes[protein] = dict(sorted(counts.items()))

    accumulated = 0
    percents = []
    for layer in sorted(counts):
        accumulated += counts[layer]
        percents.append(100 * accumulated / total_proteins)
    cumulative_percent[protein] = percents  

#Steps needed to arrive at 50%, at 90%
print("group | protein| degree | steps 50% | steps 90% | layers")
for group in start_proteins:
    for protein in start_proteins[group]:
        percents = cumulative_percent[protein]
        steps_50 = next(i for i, p in enumerate(percents) if p >= 50)
        steps_90 = next(i for i, p in enumerate(percents) if p >= 90)
        print(group, "|", protein, "|", protein_degree[protein], "|",
              steps_50, "|", steps_90, "|", layer_sizes[protein])
import matplotlib.pyplot as plt
protein_names = {
    # hubs
    "4914": "NTRK1",
    "351": "APP",
    "1994": "ELAVL1",
    # intermediate
    "5460": "POU5F1",
    "3622": "ING2",
    "5333": "PLCD1",
    # peripheral
    "731": "C8A",
    "84059": "ADGRV1",
    "11132": "CAPN10",
}

group_colors = {"hub": "#d62728", "intermediate": "#1f77b4", "peripheral": "#2ca02c"}
line_styles = ["-", "--", ":"]

plt.figure(figsize=(7, 4.5))
for group in start_proteins:
    for i, protein in enumerate(start_proteins[group]):
        percents = cumulative_percent[protein]      # % acumulado tras 0, 1, 2... pasos
        steps = range(len(percents))
        plt.plot(steps, percents, marker="o", color=group_colors[group],
                 linestyle=line_styles[i], label=group + " " + protein_names[protein] + " (" + protein + ")")

# líneas de referencia del 50 % y el 90 %
plt.axhline(50, color="grey", linestyle="--", linewidth=0.8)
plt.axhline(90, color="grey", linestyle=":", linewidth=0.8)
plt.text(0.05, 51, "50 %", color="grey", fontsize=8)
plt.text(0.05, 91, "90 %", color="grey", fontsize=8)

plt.xlabel("Number of BFS steps from the starting protein")
plt.ylabel("% of the network reached (cumulative)")
plt.title("Spread of influence: BFS layer by layer")
plt.legend(fontsize=7, loc="lower right")
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("fig_bfs_cumulative_reach.png", dpi=200)
plt.close()
import pandas as pd

rows = []
for group in start_proteins:
    for protein in start_proteins[group]:
        percents = cumulative_percent[protein]
        layers = layer_sizes[protein]
        rows.append({
            "Group": group,
            "Protein (ID)": protein,
            "Gene": protein_names[protein],
            "Degree": protein_degree[protein],
            "Layer 1": layers.get(1, 0),
            "Layer 2": layers.get(2, 0),
            "% reached in 1 step": round(percents[1], 1),
            "% reached in 2 steps": round(percents[2], 1),
            "Steps to 50%": next(i for i, p in enumerate(percents) if p >= 50),
            "Steps to 90%": next(i for i, p in enumerate(percents) if p >= 90),
            "Max depth": max(layers),
        })

results_table = pd.DataFrame(rows)


# 3) guardarla como imagen para pegarla en el informe
fig, ax = plt.subplots(figsize=(13, 3.5))
ax.axis("off")
table_img = ax.table(cellText=results_table.values, colLabels=results_table.columns,
                     loc="center", cellLoc="center")
table_img.auto_set_font_size(False)
table_img.set_fontsize(8)
table_img.scale(1, 1.5)
plt.savefig("table_bfs_results.png", dpi=200, bbox_inches="tight")
plt.close()
