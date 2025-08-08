from Bio import SeqIO
from Bio.Seq import Seq
import matplotlib.pyplot as plt
from collections import Counter

# Baca FASTA file
record = SeqIO.read("sequence.fasta", "fasta")
dna_seq = record.seq

# Transcribe (DNA -> RNA)
rna_seq = dna_seq.transcribe()

# Translate (RNA -> Protein)
protein_seq = rna_seq.translate(to_stop=True)

# Print result
print("DNA sequence:\n", dna_seq)
print("RNA sequence:\n", rna_seq)
print("Protein sequence:\n", protein_seq)

# Simpan ke file
with open("output.txt", "w") as f:
    f.write(f"DNA:\n{dna_seq}\n\n")
    f.write(f"RNA:\n{rna_seq}\n\n")
    f.write(f"Protein:\n{protein_seq}\n")

# Codon frequency
codons = [str(rna_seq)[i:i+3] for i in range(0, len(rna_seq)-2, 3)]
codon_counts = Counter(codons)

# Plot codon usage
plt.figure(figsize=(10,5))
plt.bar(codon_counts.keys(), codon_counts.values(), color='skyblue')
plt.title("Codon Usage Frequency")
plt.xlabel("Codons")
plt.ylabel("Count")
plt.tight_layout()
plt.savefig("codon_usage.png")
plt.show()
