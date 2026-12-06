# Mystery Meat Report

## Overview
This repository contains the complete reproducible workflow for identifying unknown meat samples for the Bristol Bacteria Meat Mystery. 

## Software & Dependencies
* **Operating System:** macOS Sequoia `15.8.1` (`osx-64` / `x86_64-apple-darwin20`)
* **Environment Manager:** [Miniforge3](https://github.com) (configured with `conda-forge` and `bioconda` channels)
* **Python:** `v3.14.10` 
* **R:** `v4.6.1` 
* **Python Libraries:** **[Biopython](https://biopython.org)** (`Bio.SeqIO`, `Bio.AlignIO`, `Bio.Seq`, `Bio.SeqRecord`)
* **Alignment Software:** **[MAFFT](https://cbrc.jp)** (installed via `bioconda`).
* **R Packages:** **`BiocManager`**, **`DECIPHER`**, **`treesurgeon`**, **`cluster`**, **`stringr`** 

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
Once the representative sequences are selected, find them and put them in a named folder (e.g. "Representative_seq"). Move it into the working directory. 
Use Python to identify plausible open reading frames (ORFs) in each representative sequence. Python code can be written and executed in Visual Studio Code.

```python
    from pathlib import Path
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

from pathlib import Path
from Bio import SeqIO

#Minimum length of amino acid defined as 50 and using table 1 of NCBI genetic translation table to translate into protein sequences
def find_orfs_in_fasta(
    fasta_path: str | Path, min_aa_len: int = 50, table_id: int = 1
):

#Create a dictionary containing both the forward strand and reverse strand and stores stop codons.
    record = SeqIO.read(fasta_path, "fasta")  
    dna_seq = record.seq.upper().replace("U", "T")
    strands = {"+": dna_seq, "-": dna_seq.reverse_complement()}
    stop_codons = {"TAA", "TAG", "TGA"}

#Find the plausible ORFs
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

#Filters sequences shorter than minimum length of amino acids
                    if aa_len >= min_aa_len:
                        plausible_orfs.append({
                            "frame": f"{strand}{frame + 1}",
                            "start": start_pos + 1,
                            "end": i + 3,
                            "aa_len": aa_len,
                            "protein": orf_dna[:-3].translate(table=table_id),
                        })
                    start_pos = None
#Sort ORFs from longest to shortest 
   plausible_orfs.sort(key=lambda x: x["aa_len"], reverse=True)

#Print out the ORFs
print("=" * 42)
print(f"File: {fasta_path.name} | ID: {record.id} ({len(dna_seq)} bp)")

    if not plausible_orfs:
        print(f"No ORFs >= {min_aa_len} aa found.\n")
        return

    for idx, orf in enumerate(plausible_orfs, 1):
        print(f"ORF {idx} ({orf['frame']}): {orf['start']}..{orf['end']} ({orf['aa_len']} aa)")
        print(f"Protein: {orf['protein']}\n")
for file_path in sorted(Path("Representative_seq").glob("*.fasta")):
    find_orfs_in_fasta(file_path)
```
        
Look at the ORFs of each sequence and select the longest ORF. Copy and paste the ORF from each sequence into one separate file. Label each ORF with ">" followed by the sequence name as these sequences should be in FASTA format. 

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

#Import the 5 representative sequences 
input_files = [
    "seq022.txt",
    "seq037.txt",
    "seq047.txt",
    "seq062.txt",
    "seq069.txt"
]

records = []
for filename in input_files:
    with open(filename, "r") as f:
        content = f.read().strip()
        
    if content.startswith(">"):
        records.extend(list(SeqIO.parse(filename, "fasta")))
    else:
        seq_id = os.path.splitext(filename)
        seq_str = "".join(content.splitlines())
        records.append(SeqRecord(Seq(seq_str), id=seq_id, description=""))

print(f"Loaded {len(records)} total sequences:")
for r in records:
    print(f" - {r.id} (length: {len(r.seq)})")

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

* **Platform & Package Manager:** macOS (`osx-64`) via Miniforge (`conda-forge` and `bioconda` channels)
* **Python:** `biopython` (`SeqIO`, `Seq`, `SeqRecord`, `Bio.Align`, `Bio.Phylo.TreeConstruction`), `pathlib` (`Path`), `os`, `subprocess`
* **External Tools:** `mafft` (via Bioconda)
* **R:** `BiocManager`, `DECIPHER`, `ape`, `cluster`, `ggplot2`, `stringr`, `remotes`
* **GitHub Packages (R):** `treesurgeon` (installed via `remotes`)
* **Input Data:** Plain-text (`.txt`) sequence files
* **Sequence Alignment (`mafft`):** Run via Python `subprocess` using default parameters (`FFT-NS-2` progressive alignment algorithm)
* **Phylogenetic Tree Construction (`Bio.Phylo.TreeConstruction`):** 
 * **Distance Model (`Bio.Phylo.TreeConstruction`):** `blosum62` (protein substitution matrix)
  * **Pairwise Distance Matrix (`Bio.Phylo.TreeConstruction`):** Calculated on `cleaned_alignment` using the `blosum62` substitution matrix
* **Random Subsampling (R):** `set.seed(1)` used to randomly sample `n = 4` sequences from the DNA alignment (`dna_bin`)
* **Ordination & Clustering (R):**
  * **Distance Metric:** Euclidean distance (`dist()`) computed on PCoA coordinates (`pcoa_coords`)
  * **Clustering Algorithm:** K-means clustering (`kmeans()`) using `set.seed(123)`, `centers = optimal_k`, and `nstart = 25`
* **Tree Processing (`DECIPHER`, `ape`, `treesurgeon`):** Run using default parameters


---

## Reflection

### Combination of Python and R
Python (`Biopython`, `pathlib`, `subprocess`) provides automated file reading, sequence formatting, and carry out external command-line tools like `MAFFT`. 
R (`ape`, `DECIPHER`, `treesurgeon`, `cluster`, `ggplot2`) provides statistical analysis, clustering and data visualisation

### Sequence Alignment & Evolutionary Distance (`MAFFT` & `BLOSUM62`)
* **`MAFFT` (`FFT-NS-2`)** MAFFT provides multiple sequence alignment across protein sequences of varying divergence levels.
* **`BLOSUM62` substitution matrix** `BLOSUM62` scores amino acid substitutions based on observed evolutionary frequencies and similarities of amino acids. 

### PCoA & K-Means Clustering (`nstart = 25`, `set.seed(123)`)
* **PCoA carried out before K-means** K-means clustering requires standard numerical coordinates so cannot be used on raw sequence alignments or raw distance scores. Principal Coordinates Analysis (PCoA) converts sequence distances into standard coordinates (pcoa_coords) while keeping the differences between sequences. 
* **`nstart = 25` and `set.seed(123)`** K-means is sensitive to random initial centroid placement, running `25` random starts (`nstart = 25`) helps to find the best overall grouping. Fixing `set.seed(123)` ensures the exact same clusters every time you run the code.



