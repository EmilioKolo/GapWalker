#!bin/bash

# Define variables
CONSENSUS_3511="./output/3511_full_pipeline/05-concatenate-evaluate/output_full_consensus.fasta"
CONSENSUS_3512="./output/3512_full_pipeline/05-concatenate-evaluate/output_full_consensus.fasta"
CONSENSUS_3567="./output/3567_full_pipeline/05-concatenate-evaluate/output_full_consensus.fasta"
CONSENSUS_3569="./output/3569_full_pipeline/05-concatenate-evaluate/output_full_consensus.fasta"
ANCHOR_A="./data/anchorA.fasta"
ANCHOR_B="./data/anchorB.fasta"
CHR_C_REF="./data/C_glabrata_CBS138_ChrC.fasta"

# Align fasta output to anchorA, anchorB and reference with minimap2
minimap2 -ax asm20 $ANCHOR_A $CONSENSUS_3511 > output/3511_full_pipeline/3511_to_anchorA.sam
minimap2 -ax asm20 $ANCHOR_B $CONSENSUS_3511 > output/3511_full_pipeline/3511_to_anchorB.sam
minimap2 -ax asm20 $CHR_C_REF $CONSENSUS_3511 > output/3511_full_pipeline/3511_to_ref.sam

minimap2 -ax asm20 $ANCHOR_A $CONSENSUS_3512 > output/3512_full_pipeline/3512_to_anchorA.sam
minimap2 -ax asm20 $ANCHOR_B $CONSENSUS_3512 > output/3512_full_pipeline/3512_to_anchorB.sam
minimap2 -ax asm20 $CHR_C_REF $CONSENSUS_3512 > output/3512_full_pipeline/3512_to_ref.sam

minimap2 -ax asm20 $ANCHOR_A $CONSENSUS_3567 > output/3567_full_pipeline/3567_to_anchorA.sam
minimap2 -ax asm20 $ANCHOR_B $CONSENSUS_3567 > output/3567_full_pipeline/3567_to_anchorB.sam
minimap2 -ax asm20 $CHR_C_REF $CONSENSUS_3567 > output/3567_full_pipeline/3567_to_ref.sam

minimap2 -ax asm20 $ANCHOR_A $CONSENSUS_3569 > output/3569_full_pipeline/3569_to_anchorA.sam
minimap2 -ax asm20 $ANCHOR_B $CONSENSUS_3569 > output/3569_full_pipeline/3569_to_anchorB.sam
minimap2 -ax asm20 $CHR_C_REF $CONSENSUS_3569 > output/3569_full_pipeline/3569_to_ref.sam

# Convert SAM to BAM, sort and index
for sample in 3511 3512 3567 3569; do
    samtools view -bS output/${sample}_full_pipeline/${sample}_to_anchorA.sam | samtools sort -o output/${sample}_full_pipeline/${sample}_to_anchorA.bam
    samtools index output/${sample}_full_pipeline/${sample}_to_anchorA.bam
    samtools view -bS output/${sample}_full_pipeline/${sample}_to_anchorB.sam | samtools sort -o output/${sample}_full_pipeline/${sample}_to_anchorB.bam
    samtools index output/${sample}_full_pipeline/${sample}_to_anchorB.bam
    samtools view -bS output/${sample}_full_pipeline/${sample}_to_ref.sam | samtools sort -o output/${sample}_full_pipeline/${sample}_to_ref.bam
    samtools index output/${sample}_full_pipeline/${sample}_to_ref.bam
done
