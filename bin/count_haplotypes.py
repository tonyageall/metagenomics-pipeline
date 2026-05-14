#!/usr/bin/env python3
"""Count unique protein haplotypes per gene cluster from CD-HIT output."""
import sys
from collections import defaultdict

def parse_clstr(clstr_file):
    clusters = defaultdict(list)
    current = None
    with open(clstr_file) as f:
        for line in f:
            if line.startswith('>Cluster'):
                current = line.strip().split()[1]
            elif current is not None:
                seq_id = line.split('>')[1].split('...')[0]
                clusters[current].append(seq_id)
    return clusters

def main():
    proteins_faa = sys.argv[1]
    clstr_file = sys.argv[2]

    # Count sequences per cluster (each unique sequence = 1 haplotype at 100% identity)
    clusters = parse_clstr(clstr_file)

    print("cluster_id\tnum_haplotypes\trepresentative\tmembers")
    for cid, members in sorted(clusters.items(), key=lambda x: len(x[1]), reverse=True):
        print(f"{cid}\t{len(members)}\t{members[0]}\t{','.join(members)}")

if __name__ == '__main__':
    main()
