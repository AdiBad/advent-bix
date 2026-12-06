"""
Goal: Find number of represillator genes (unique set of at least 3 genes 
that cuase an odd number of inhibitions within a loop).
"""

gene_network_file = r'D:\CodingProjects\advent-bix\data\day_5\network.txt'

with open(gene_network_file, 'r') as fil:
    gene_network_data = fil.readlines()

SYMBOL_MAP = {
    '->':'activate',
    '-|': 'inhibit'
}
gene_network = {}
for line in gene_network_data:
    gene_1, symbol, gene_2 = line.strip().split(' ')
    if gene_1 not in gene_network.keys():
        (anti_symbol,)=set(SYMBOL_MAP)-{symbol}
        gene_network[gene_1]={
            symbol:[gene_2], anti_symbol: []}
    else:
        gene_network[gene_1][symbol].append(gene_2)

def activity_definition(symbol_map:dict, activity_map:dict, gene_network:dict,
                        visited:set, start:str, inhibitions:int)->int:
    count = 0
    for symbol in symbol_map.keys():
        for act_on_gene in activity_map[symbol]: 
            n_inhib = inhibitions + (symbol == '-|')
            if act_on_gene == start:
                if len(visited) >= 3 and n_inhib % 2 == 1:
                    count += 1
            elif act_on_gene not in visited and act_on_gene in gene_network:
                count += activity_definition(
                    symbol_map, gene_network[act_on_gene], gene_network,
                    visited | {act_on_gene}, start, n_inhib)
    return count
counter = 0
for gene in gene_network:
    counter += activity_definition(
        SYMBOL_MAP, gene_network[gene], gene_network,
        visited={gene}, start=gene, inhibitions=0)
print(counter)
    

    