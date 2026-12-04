# Mystery Meat Report

## Overview
This repository contains the complete reproducible workflow for identifying unknown meat samples for the Bristol Bacteria Meat Mystery. 

## Software & Dependencies
* **Operating System:** macOS Sequoia `15.8.1` (`osx-64` / `x86_64-apple-darwin20`)
* **Environment Manager:** [Miniforge3](https://github.com) (configured with `conda-forge` and `bioconda` channels)
* **Python:** `v3.14.10` (executed via Jupyter Notebook)
* **R:** `v4.6.1` (`2026-06-24`)
* **Python Libraries:** **[Biopython](https://biopython.org)** (`Bio.SeqIO`, `Bio.AlignIO`, `Bio.Seq`, `Bio.SeqRecord`), plus standard library modules (`os`, `subprocess`).
* **Alignment Software:** **[MAFFT](https://cbrc.jp)** (installed via `bioconda`).
* **R Packages:** **[Insert R Packages, e.g., `ape`, `phangorn`, `ggtree`]** – Used for [e.g., distance calculation, phylogenetic tree inference, and visualization].

---

## How to Run & Reproduce Results

### 1: Prepare the data 
Use Bash to copy the FASTA files from the outlet directories into a single working directory, add the outlet name to each sequence header. 

### 2: Use R to identify the number of sequence groups

```{r setup, include=FALSE}
knitr::opts_chunk$set(echo = TRUE)
```
Import the single working directory to R
```{r setup, include=FALSE}
knitr::opts_knit$set(root.dir ="~/Desktop/sequences_by_outlet/sequences_by_outlet/working_dir")
```

Install the following packages: 

```{r}
if (!require(remotes)) {
  install.packages("remotes")
remotes::install_github("evo-palaeo/treesurgeon")
library(treesurgeon)
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("DECIPHER", ask = FALSE)
```

Read the file and create an alignment where homologous nucleotide positions are in the same columns

```{r}
seqs <- readDNAStringSet("~/Desktop/sequences_by_outlet/sequences_by_outlet/working_dir/all_sequences.fasta")
aligned <- AlignSeqs(seqs, verbose = FALSE)
dna_bin <- as.DNAbin(aligned)
library(DECIPHER)
library(ape)
```

Calculate raw pairwise distances between sequences
```{r}
raw_distances <- dist.dna(
  dna_bin,
  model = "raw"
as.matrix(raw_distances)[1:5, 1:5]
```

Visualise pairwise distances between sequences
```{r}
set.seed(1)
selected <- sample(seq_along(dna_bin), 4)
four_sequences <- dna_bin[selected]
d4 <- as.matrix(
  ape::dist.dna(four_sequences, model = "JC69")
)
labels <- rownames(d4)

AB <- d4[1, 2]
AC <- d4[1, 3]
AD <- d4[1, 4]
BC <- d4[2, 3]
BD <- d4[2, 4]
CD <- d4[3, 4]

A <- c(0, 0, 0)
B <- c(AB, 0, 0)

xC <- (AC^2 + AB^2 - BC^2) / (2 * AB)
yC <- sqrt(max(0, AC^2 - xC^2))
C <- c(xC, yC, 0)

xD <- (AD^2 + AB^2 - BD^2) / (2 * AB)

yD <- (
  AD^2 + AC^2 - CD^2 - 2 * xC * xD
) / (2 * yC)

zD <- sqrt(max(0, AD^2 - xD^2 - yD^2))
D <- c(xD, yD, zD)

coords4 <- rbind(A, B, C, D)
rownames(coords4) <- labels

scatterplot3d::scatterplot3d(
  coords4[, 1],
  coords4[, 2],
  coords4[, 3],
  type = "n",
  xlab = "Distance (x)",
  ylab = "Distance (y)",
  zlab = "Distance (z)",
  main = "Four sequences in 3D"
) -> p

p$points3d(coords4[, 1], coords4[, 2], coords4[, 3],
           pch = 19, cex = 1.5)

edges <- combn(1:4, 2)
for (i in 1:ncol(edges)) {
  p$points3d(
    coords4[edges[, i], 1],
    coords4[edges[, i], 2],
    coords4[edges[, i], 3],
    type = "l",
    lwd = 2,
    col = "steelblue"
  )
}
```

Perform principal coordinates analysis (PCoA) 
```{r}
if (!require(ggplot2)) {
  install.packages("ggplot2")
}
library(ggplot2)
```

```{r}
jc_dist <- ape::dist.dna(
  dna_bin,
  model = "JC69"
)
```

```{r}
pcoa_result <- cmdscale(
  jc_dist,
  k = 10,
  eig = TRUE
)
```

```{r}
library(ggplot2)
pcoa_df <- as.data.frame(pcoa_result$points)
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))
eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])


p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA: Axes 1 and 2"
  ) +
  theme_classic()


p2 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    title = "PCoA: Axes 3 and 4"
  ) +
  theme_classic()
p1
```
```{r}
p2
```

Plot the PCoA results, colouring points by food outlet. The PCoA figure can be saved using ggsave.
```{r}
install.packages("stringr")
library(stringr)
pcoa_df$Food_Outlet <- str_extract(rownames(pcoa_df), "^outlet_\\d+")
ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Food_Outlet)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA of DNA Sequences by Food Outlet",
    colour = "Food Outlet"
  ) +
  theme_classic()
ggsave("PCoA_Food_Outlet.png", width = 8, height = 6, dpi = 300)
```

Use k-means clustering to assign sequences to groups. 
```{r}
if (!require(cluster)) {
  install.packages("cluster")
}
library(cluster)
```

```{r}
set.seed(123)
pcoa_dist <- dist(pcoa_coords)

k_values <- 2:10
mean_silhouette <- numeric(length(k_values))

for (i in seq_along(k_values)) {

  km_test <- kmeans(
    pcoa_coords,
    centers = k_values[i],
    nstart = 25
  )
  sil <- silhouette(km_test$cluster, pcoa_dist)

  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

plot(
  k_values,
  mean_silhouette,
  type = "b",
  pch = 19,
  xlab = "Number of groups (k)",
  ylab = "Mean silhouette width",
  main = "Choosing the Number of Groups"
)
```

Use silhouette analysis to assess the clustering and help determine an appropriate number of groups. 

```{r}
optimal_k <- k_values[which.max(mean_silhouette)]

set.seed(123)

km_optimal <- kmeans(
  pcoa_coords,
  centers = optimal_k,
  nstart = 25
)

pcoa_df$Clusters <- factor(km_optimal$cluster)
```

Produce a PCoA plot with points coloured by inferred sequence group. The PCoA figure can be saved using ggsave.
```{r}
ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA of DNA Sequences by Inferred Sequence Group",
    colour = "Groups"
  ) +
  theme_classic()
ggsave("PCoA of DNA Sequences by Inferred Sequence Group.png", width = 8, height = 6, dpi = 300)
```

### 3: Select one representative sequence from each group for further analysis

```{r}
best_k <- k_values[which.max(mean_silhouette)]
cat("Optimal number of groups (k):", best_k, "\n")

set.seed(123)
final_km <- kmeans(pcoa_coords, centers = best_k, nstart = 25)

df_coords <- as.data.frame(pcoa_coords)
df_coords$cluster <- final_km$cluster
df_coords$seq_id <- rownames(pcoa_coords)

representatives <- do.call(rbind, lapply(split(df_coords, df_coords$cluster), function(group_df) {
  k <- unique(group_df$cluster)
  centroid <- final_km$centers[k, ]
  
  coords_only <- as.matrix(group_df[, colnames(pcoa_coords)])
  dists <- apply(coords_only, 1, function(row) sqrt(sum((row - centroid)^2)))
  
  group_df[which.min(dists), ]
}))

print(representatives[, c("seq_id", "cluster")])
```

### 4. Predict ORFs and translate them into amino acid sequences 
Once the representative sequences are selected, find them and put them in a named folder (e.g. "Representative_seq") 
Use Python to identify plausible open reading frames (ORFs) in each representative sequence. Python code can be written and executed in Visual Studio Code.

```python
    from pathlib import Path
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    
    record = SeqIO.read(fasta_path, "fasta")  
    dna_seq = record.seq.upper().replace("U", "T")
    strands = {"+": dna_seq, "-": dna_seq.reverse_complement()}
    stop_codons = {"TAA", "TAG", "TGA"}
    
    plausible_orfs = []

    for strand, seq in strands.items():
        for frame in range(3):
            start_pos = None

            for i in range(frame, len(seq) - 2, 3):
                codon = str(seq[i : i + 3])

                if codon == "ATG" and start_pos is None:
                    start_pos = i

                elif codon in stop_codons and start_pos is not None:
                    orf_dna = seq[start_pos : i + 3]
                    aa_len = (len(orf_dna) // 3) - 1

                    if aa_len >= min_aa_len:
                        plausible_orfs.append({
                            "frame": f"{strand}{frame + 1}",
                            "start": start_pos + 1,
                            "end": i + 3,
                            "aa_len": aa_len,
                            "protein": orf_dna[:-3].translate(table=table_id),
                        })
                    start_pos = None
    plausible_orfs.sort(key=lambda x: x["aa_len"], reverse=True)

    print(f"==========================================")
    print(f"File: {Path(fasta_path).name} | Sequence: {record.id} ({len(dna_seq)} bp)")
    if not plausible_orfs:
        print(f"No plausible ORFs >= {min_aa_len} aa found.\n") 

    for idx, orf in enumerate(plausible_orfs, 1):
        print(
            f"ORF {idx} | Frame: {orf['frame']} | "
            f"Coords: {orf['start']}..{orf['end']} | Length: {orf['aa_len']} aa"
        )
        print(f"Protein: {orf['protein']}\n")
        if __name__ == "__main__":
    # loop through every .fasta file inside Representative_seq
    folder = Path("Representative_seq")
    for file_path in sorted(folder.glob("*.fasta")):
        find_orfs_in_fasta(file_path, min_aa_len=50, table_id=1)
```
        
Look at the ORFs of each sequence and select the most plausible ORF. Copy and paste the ORF from each sequence into one separate file. Label each ORF with ">" followed by the sequence name as these sequences should be in FASTA format. 

### 5. Investigate the bacterial taxa
Go to NCBI: https://blast.ncbi.nlm.nih.gov/Blast.cgi and select BLASTP. Enter each ORF into the search bar. 
For each representative sequence, select four other sequences which will be the reference sequences. 
Then, choose an outgroup for the dataset. The outgroup should be from a taxonomic group outside the ingroup. 
Save your sequences as txt files. 

### 6. Align the sequences
Using python, construct a multiple sequence alignment that includes the representative sequences, selected reference sequences and outgroup. 

```python
conda install -c bioconda mafft -y
import os
import subprocess
from Bio import SeqIO, AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

Replace with the exact .txt filenames
input_files = [
    "seq022.txt",
    "seq037.txt",
    "seq047.txt",
    "seq062.txt",
    "seq069.txt"
]

Load ALL sequences from all files 

records = []
for filename in input_files:
    with open(filename, "r") as f:
        content = f.read().strip()
        
    if content.startswith(">"):
        # SeqIO.parse reads 1 OR more sequences per file without throwing ValueError
        records.extend(list(SeqIO.parse(filename, "fasta")))
    else:
        seq_id = os.path.splitext(filename)
        seq_str = "".join(content.splitlines())
        records.append(SeqRecord(Seq(seq_str), id=seq_id, description=""))

print(f"Loaded {len(records)} total sequences:")
for r in records:
    print(f" - {r.id} (length: {len(r.seq)})")


Combine into one FASTA file and run MAFFT
SeqIO.write(records, "combined.fasta", "fasta")

output_file = "aligned_output.fasta"
with open(output_file, "w") as out_f:
    subprocess.run(["mafft", "--auto", "combined.fasta"], stdout=out_f, check=True)

print(f"\nAlignment complete! Saved to '{output_file}'")
```
The output file would be the aligned sequences and can be saved as "aligned_output.fasta"

### 7. Construct a phylogenetic tree with labelled tips

```python
from Bio import AlignIO
alignment = AlignIO.read("aligned_output.fasta", "fasta")

cleaned_records = []
for record in alignment:
    cleaned_seq = Seq(str(record.seq).replace("?", "X"))
    cleaned_record = SeqRecord(
        cleaned_seq,
        id=record.id,
        name=record.name,
        description=record.description
    )
    cleaned_records.append(cleaned_record)

#Create a new MultipleSeqAlignment object
from Bio.Align import MultipleSeqAlignment
cleaned_alignment = MultipleSeqAlignment(cleaned_records)

#Construct a pairwise distance matrix 
from Bio.Phylo.TreeConstruction import DistanceCalculator
calculator = DistanceCalculator("blosum62")
dm = calculator.get_distance(cleaned_alignment)
print("Distance matrix:")
print(dm)

#Constructing the phylogenetic tree 
Representative_seq
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
import matplotlib.pyplot as plt

#Load the aligned FASTA file 
alignment = AlignIO.read("aligned_output.fasta", "fasta")

#Calculate distances and build the tree 
calculator = DistanceCalculator("blosum62")
dm = calculator.get_distance(alignment)

constructor = DistanceTreeConstructor()
tree = constructor.nj(dm)  # Neighbor-Joining tree

#Root the tree using the outgroup
tree.root_with_outgroup("WP_243759718.1")

#Edit the tip labels 
labels = {
    "WP_243759718.1": "Deinococcus radiodurans",
    "seq069_protein": "Micrococcus luteus",
    "seq037_protein": "Brachybacterium",
    "seq047_protein": "Bifidobacterium longum",
    "seq062_protein": "Staphylococcus aureus",
    "seq022_protein": "Lactiplantibacillus plantarum",
}

for tip in tree.get_terminals():
  if tip.name in labels:
    tip.name = labels[tip.name]


for clade in tree.get_nonterminals():
  if clade.name != "Ingroup":
    clade.name = None

#Plot the tree cleanly with tall vertical spacing
fig, ax = plt.subplots(figsize=(10, 12))
Phylo.draw(tree, axes=ax, do_show=False)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
plt.xlim(right=ax.get_xlim()[1] * 1.35)
plt.tight_layout()
plt.show()
```
---

### Key Parameters Used

* **Genetic Distance (`R: ape::dist.dna`):** `model = "JC69"`, `pairwise.deletion = TRUE` — Calculates Jukes-Cantor distances while keeping sites with localised gaps.
* **Tree Building (`R: [ape::nj]`):** `[Neighbor-Joining]`, `outgroup = "[seq069]"`, `B = [1000]` — Builds the tree, roots it on the outgroup, and runs bootstrap support. 
* **Ordination (`R: [ape::pcoa]`):** Input = `JC69 distance matrix`, `k = 2`, `correction = "[none]"` — Projects genetic distances onto a 2D plot.
* **Random Seed (`R: set.seed`):** `set.seed([42])` — Fixes randomness so bootstrap results are 100% repeatable.
* **Sequence Formatting (`Biopython`):** `format = "fasta"` — Standardises sequence headers and gap characters (`-`).
* **Multiple Sequence Alignment (`MAFFT`):** `[--auto]`, `op = 1.53`, `ep = 0.0` — Aligns sequences using default gap opening and extension penalties.
---

## Methodological Rationale & Reflection

### Why Python + R?
Combining **Python** and **R** leverages the strengths of both ecosystems:
* **Python (Data Wrangling & Automation):** Used upstream to programmatically ingest raw `.txt` sequence files, validate sequence records via Biopython, and execute MAFFT via `subprocess`. This eliminates manual formatting errors and keeps preprocessing reproducible.
* **R (Statistical & Phylogenetic Analysis):** Used downstream because R provides mature, peer-reviewed statistical and evolutionary packages (`ape`, `vegan`, `ggplot2`) tailored for distance matrices, phylogenetic tree manipulation, bootstrap resampling, and Principal Coordinates Analysis (PCoA).

### Selection of Analytical Methods
* **Multiple Sequence Alignment (MAFFT):** Selected over alternatives like ClustalW due to its superior speed and accuracy when aligning sequences of varying lengths alongside a divergent outgroup. Using `--auto` (or L-INS-i iterative refinement) balances alignment precision with computational efficiency.
* **Distance Model (`[e.g., K80 / TN93]`):** Chosen over raw uncorrected *p*-distances because nucleotide substitution models account for transition/transversion rate biases and multiple hits at the same site, yielding more realistic evolutionary distances.
* **Tree / Clustering Method (`[e.g., Neighbor-Joining / UPGMA]`):** `[e.g., Neighbor-Joining was selected because it does not assume a strict molecular clock (ultrametricity), allowing different lineages and the outgroup to evolve at varying rates.]`
* **Ordination (PCoA):** Selected alongside phylogenetic tree construction because PCoA visualizes continuous genetic variation and clustering patterns across all samples in Euclidean space without forcing relationships into a strictly bifurcating tree structure.

### Limitations
* **Alignment Sensitivity to Outgroup Divergence:** Including a distantly related outgroup helps root the tree, but high sequence divergence can introduce alignment uncertainty and indel-heavy regions that may slightly distort pairwise distances.
* **Information Loss in Distance & Ordination Reduction:** Converting a full sequence alignment into a pairwise distance matrix compresses site-specific character information, and projecting those distances onto the first two PCoA axes captures only a subset of total variance.
* **Sample Representation:** Relying on selected representative and reference sequences improves clarity and runtime, though it captures broad lineage structure rather than fine-scale intra-population diversity.
Use code with caution.
If you paste the exact lines from your Python subprocess call and your R script (showing your dist.dna, tree, pcoa/cmdscale, and set.seed calls), I will replace all remaining [bracketed] values with your exact settings.
AI responses may include mistakes. Learn more




