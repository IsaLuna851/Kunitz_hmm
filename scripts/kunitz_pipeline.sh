#!/bin/bash
# ============================================================
# Kunitz domain HMM pipeline
# Isabelle Luna Giavatto
# Bioinformatics Master's Degree, University of Bologna
# ============================================================

# ============================================================
# STEP 1 - DATASET CONSTRUCTION
# Parse the custom PDB report CSV, keeping only rows with
# 4 columns (sequence rows), filtering by sequence length
# (40-80 aa), and formatting as FASTA with >PDBID:chain header
# ============================================================

awk -F "," '{if ($1!="") {a=$1}; if (NF==4 && length($2)<80 && length($2)>40) print a,$3,$2}' \
    rcsb_pdb_custom_report_20260414150716.csv \
    | tr -d '"' \
    | awk '{print ">"$1":"$2; print $3}' \
    > pdb_seqs_right.txt

# Extract list of PDBID:chain identifiers
grep ">" pdb_seqs_right.txt | tr -d ">" > pdb_list_id_right.txt

# ============================================================
# STEP 2 - REDUNDANCY REMOVAL WITH MMseqs2 (done online)
# Parameters: sequence identity = 0.9, coverage = 0.9
# Output: mmseqs2_right.out
# Extract representative cluster IDs
# ============================================================

grep ">" mmseqs2_right.out | tr -d ">" > seq.cluster

# ============================================================
# STEP 3 - DOWNLOAD PDB FILES AND EXTRACT CHAINS
# ============================================================

# Extract unique PDB IDs (without chain)
cut -d ":" -f 1 seq.cluster | sort -u > pdb_only_id.txt

# Download full PDB files
for i in $(cat pdb_only_id.txt); do
    wget -q "https://files.rcsb.org/download/${i}.pdb"
done

# Extract individual chains using custom Python script
while IFS=: read -r pdb chain; do
    python3 extract_chain.py "${pdb}.pdb" "$chain" > "${pdb}_${chain}.pdb"
done < seq.cluster

# ============================================================
# STEP 4 - MULTIPLE STRUCTURAL ALIGNMENT WITH FoldMason
# Done via FoldMason web server (https://foldmason.foldseek.com)
# Input: individual chain PDB files
# Output: foldmason_aa.fa (MSA in FASTA format)
# Sequences with alignment coverage < 70% were discarded:
# 3U1J_A, 2IJO_A, 5YVU_A, 5YW1_A
# ============================================================

# Move discarded structures to separate folder
mv 2IJO_A.pdb scartate/
mv 3U1J_A.pdb scartate/
mv 5YVU_A.pdb scartate/
mv 5YW1_A.pdb scartate/

# ============================================================
# STEP 5 - HMM PROFILE GENERATION WITH hmmbuild
# ============================================================

hmmbuild kunitz_final.hmm "foldmason (1)/foldmason_aa.fa"

# ============================================================
# STEP 6 - PREPARE TRAINING ID LIST FOR OVERLAP REMOVAL
# Convert PDB IDs used for training to UniProt IDs
# (done via UniProt ID Mapping web tool)
# ============================================================

# Extract PDB IDs used for training from FoldMason alignment
grep ">" "foldmason (1)/foldmason_aa.fa" | tr -d ">" > final_pdbID_used.txt
cut -c 1-4 final_pdbID_used.txt > final_pdbID_used.clean

# Extract UniProt IDs from the ID mapping result
grep ">" match_train_test.fasta | cut -d "|" -f 2 > unipto_id_train.clean

# ============================================================
# STEP 7 - HMM SEARCH ON POSITIVE AND NEGATIVE DATASETS
# Positive dataset: UniProtKB reviewed + Pfam PF00014
# Negative dataset: UniProtKB reviewed, Pfam NOT PF00014
# ============================================================

hmmsearch --max --noali --tblout positive_kunitz.blast -Z 1000 kunitz_final.hmm uniprot_true_kuniz.fasta
hmmsearch --max --noali --tblout negative_kunitz.blast -Z 1000 kunitz_final.hmm negative_kunitz.fasta

# ============================================================
# STEP 8 - EXTRACT RESULTS
# ============================================================

# Extract ID and E-value from positive matches (no class label yet)
grep -v "^#" positive_kunitz.blast | awk '{print $1"\t"$8}' > positive_kunitz.match

# ============================================================
# STEP 9 - REMOVE TRAINING SEQUENCES FROM POSITIVE MATCHES
# train_vs_test.py removes sequences present in the training set
# and adds class label \t1 (positive) to the output
# ============================================================

python3 train_vs_test.py unipto_id_train.clean positive_kunitz.match positive_kunitz.clean

# ============================================================
# STEP 9 - ADD CLASS LABELS TO NEGATIVES AND HANDLE NON-MATCHES
grep -v "^#" negative_kunitz.blast | awk '{print $1"\t"$8"\t"0}' > negative_kunitz.match

# Extract all negative IDs from fasta
grep ">" negative_kunitz.fasta | awk '{print $1}' | tr -d ">" | sort > negative_kunitz.ids

# Extract IDs of negative sequences that matched the HMM
awk '{print $1}' negative_kunitz.match | sort > negative_kunitz_match.ids

# Assign placeholder E-value 100 to non-matching negatives
comm -23 negative_kunitz.ids negative_kunitz_match.ids \
    | awk '{print $1"\t100\t0"}' \
    > negative_kunitz.nonmatch

# Merge match and non-match negatives, randomize order
cat negative_kunitz.match negative_kunitz.nonmatch | sort -R > negative_kunitz.tot

# ============================================================
# STEP 10 - 2-FOLD CROSS VALIDATION DATASET SPLIT
# 398 positives split into 199+199
# 574229 negatives split into 287115+287114
# ============================================================

# Split positives
head -n 199 positive_kunitz.clean > kunitz_set1.txt
tail -n 199 positive_kunitz.clean > kunitz_set2.txt

# Append negatives
head -n 287115 negative_kunitz.tot >> kunitz_set1.txt
tail -n 287114 negative_kunitz.tot >> kunitz_set2.txt

# ============================================================
# STEP 11 - PERFORMANCE EVALUATION
# Evaluate MCC and accuracy across E-value thresholds 1 to 1e-15
# ============================================================

for i in `seq 1 15`; do python3 opt_metrix.py kunitz_set1.txt 1e-$i; done > kunitz_set1.results
for i in `seq 1 15`; do python3 opt_metrix.py kunitz_set2.txt 1e-$i; done > kunitz_set2.results

# Compute confusion matrix at optimal threshold (1e-8)
python3 performance.py kunitz_set1.txt 1e-8 --cm > cm_set1.txt
python3 performance.py kunitz_set2.txt 1e-8 --cm > cm_set2.txt
