"""
Goal: Find number of RNA sequences that fold into any of the 
acceptable 'snowflake' structures defined with a dot-bracket.
"""

from Bio import SeqIO

rna_tubes=r'D:\CodingProjects\advent-bix\data\day_3\fridge_tubes.fasta'

for seq in SeqIO.parse(rna_tubes, 'fasta'):
    print(seq.name, len(seq))
    
    break