#!/usr/bin/env python3

"""
Build a concatenated (supermatrix) protein alignment from per-orthogroup
alignments, for species tree inference.

Takes a directory of aligned FASTA files, one per orthogroup, whose sequences are
named after their species (as written by extract_single_copy.py), plus the
OrthoFinder Orthogroups.tsv giving the expected species list.

An orthogroup is used only if it is strictly single-copy: every species in it
represented exactly once. By default every species must be present; with
--min-occupancy below 1, an orthogroup missing some species is used when enough
are present, and the missing species are filled with gaps ('-') across its
partition, which IQ-TREE treats as missing data. Those orthogroups are concatenated in
a stable order and a RAxML-style partition file is emitted alongside, so
IQ-TREE can fit a separate model per orthogroup.

If some species have identical rows in the supermatrix, IQ-TREE can't tell them
apart, and CAFE5 can't use the zero-length branches it gives them. That is
written to --out-warning (only then), with what to do about it.

Pure standard library (no BioPython/ete3) to match the rest of bin/.
"""

import argparse
import math
import os
import sys
from collections import OrderedDict

# Occupancies offered in the warning, when below --min-occupancy
LOWER_OCCUPANCIES = (0.9, 0.8, 0.7, 0.6, 0.5)


def read_fasta(path):
    """Read a FASTA file into an OrderedDict of {header_first_token: sequence}."""
    seqs = OrderedDict()
    name = None
    chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n\r')
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(chunks)
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = ''.join(chunks)
    return seqs


def read_species(orthogroups_tsv):
    """Return the species list from the column headers of Orthogroups.tsv."""
    with open(orthogroups_tsv) as fh:
        header = fh.readline().rstrip('\n\r').split('\t')
    # First column is the orthogroup ID; the rest are species.
    return header[1:]


def min_species_for(occupancy, n_species):
    """Species an orthogroup needs at this occupancy: the rule extract_single_copy.py uses."""
    return max(min(4, n_species), math.ceil(occupancy * n_species - 1e-9))


def single_copy_counts(orthogroups_tsv):
    """For the strictly single-copy orthogroups of Orthogroups.tsv (no species with
    several genes), {number of species present: number of orthogroups}."""
    counts = {}
    with open(orthogroups_tsv) as fh:
        fh.readline()
        for line in fh:
            cells = line.rstrip('\n\r').split('\t')[1:]
            if any(',' in c for c in cells):
                continue
            present = sum(1 for c in cells if c.strip())
            counts[present] = counts.get(present, 0) + 1
    return counts


def identical_sets(blocks):
    """Sets of two or more species whose supermatrix rows are identical, each sorted."""
    by_row = {}
    for sp, parts in blocks.items():
        by_row.setdefault(''.join(parts), []).append(sp)
    return sorted(sorted(s) for s in by_row.values() if len(s) > 1)


def identical_warning(sets, n_species, n_orthogroups, n_columns, min_occupancy, counts):
    """The warning for species with identical supermatrix rows, as one string."""
    def name(sp):
        return sp[:-len('.clean')] if sp.endswith('.clean') else sp

    lines = [
        "WARNING: In the supermatrix for the IQ-TREE species tree (%d columns, from %d "
        "orthogroup%s), these species have identical sequences, so IQ-TREE can't tell "
        "them apart:" % (n_columns, n_orthogroups, '' if n_orthogroups == 1 else 's'),
    ]
    lines += ["  - " + ', '.join(name(sp) for sp in s) for s in sets]
    lines += [
        "IQ-TREE analyses two of each set and adds the others back at the end on "
        "zero-length branches, so how the tree groups the species within a set is "
        "arbitrary. CAFE5 needs every branch to be longer than zero, so if CAFE includes "
        "these species, the run is likely to stop at PRUNE_TREE or CAFE_PREP.",
        "This usually means too few orthogroups are single-copy in enough species: at "
        "least %d of the %d, with --iqtree_min_occupancy %g."
        % (min_species_for(min_occupancy, n_species), n_species, min_occupancy),
    ]
    lower = [f for f in LOWER_OCCUPANCIES if f < min_occupancy]
    if lower:
        lines.append(
            "Orthogroups single-copy in enough species at lower --iqtree_min_occupancy: " +
            ', '.join("%g: %d" % (f, sum(n for present, n in counts.items()
                                         if present >= min_species_for(f, n_species)))
                      for f in lower) + '.')
    lines += [
        ("If none of these is at least about 100, use" if lower else "Use") +
        " OrthoFinder's species tree instead: "
        "remove --iqtree_species_tree. OrthoFinder chooses the orthogroups for its tree "
        "itself, so it isn't limited this way. With --orthofinder_core it infers the tree "
        "with ASTRAL-Pro from the gene trees of all orthogroups, multi-copy ones included. "
        "Otherwise (with -M msa, the default) it allows a few species to have several "
        "copies, and lowers the share of species required until it has at least 100 "
        "orthogroups.",
        "If the supermatrix is long, identical sequences more likely mean two species in "
        "the sample sheet were given the same genome.",
    ]
    return '\n'.join(lines)


def main():
    parser = argparse.ArgumentParser(
        description='Concatenate single-copy orthogroup alignments into a supermatrix'
    )
    parser.add_argument('-m', '--msa-dir', required=True,
                        help='Directory of per-orthogroup aligned FASTA files')
    parser.add_argument('-g', '--orthogroups', required=True,
                        help='OrthoFinder Orthogroups.tsv (used to map genes to species)')
    parser.add_argument('-o', '--out-fasta', required=True,
                        help='Output concatenated FASTA alignment')
    parser.add_argument('-p', '--out-partitions', required=True,
                        help='Output RAxML-style partition file')
    parser.add_argument('--model', default='AA',
                        help="Model/datatype field written for each partition (default: AA, "
                             "letting IQ-TREE's ModelFinder choose per partition)")
    parser.add_argument('--min-occupancy', type=float, default=1.0,
                        help='Smallest fraction of species an orthogroup must contain '
                             '(default: 1.0, every species)')
    parser.add_argument('--min-orthogroups', type=int, default=1,
                        help='Fail if fewer than this many usable orthogroups are found (default: 1)')
    parser.add_argument('-w', '--out-warning', default='supermatrix_warning.txt',
                        help='Written only if some species have identical sequences in the '
                             'supermatrix: which, and what to do (default: supermatrix_warning.txt)')

    args = parser.parse_args()

    if not os.path.isdir(args.msa_dir):
        sys.exit("ERROR: alignment directory '%s' not found." % args.msa_dir)

    species = read_species(args.orthogroups)
    if not species:
        sys.exit("ERROR: no species columns found in %s" % args.orthogroups)
    species = sorted(species)
    species_set = set(species)
    if not 0 < args.min_occupancy <= 1:
        sys.exit("ERROR: --min-occupancy must be in (0, 1], got %s" % args.min_occupancy)
    min_species = min_species_for(args.min_occupancy, len(species))

    alignment_files = sorted(
        os.path.join(args.msa_dir, f)
        for f in os.listdir(args.msa_dir)
        if f.endswith(('.fa', '.faa', '.fasta', '.aln'))
    )
    if not alignment_files:
        sys.exit("ERROR: no alignment files found in %s" % args.msa_dir)

    # Accumulate per-species sequence blocks plus the partition ranges.
    blocks = OrderedDict((sp, []) for sp in species)
    partitions = []
    offset = 0
    skipped_multicopy = 0
    skipped_incomplete = 0
    skipped_ragged = 0
    present = {sp: 0 for sp in species}
    n_gap_cells = 0

    for path in alignment_files:
        og = os.path.splitext(os.path.basename(path))[0]
        seqs = read_fasta(path)
        if not seqs:
            continue

        # Group this orthogroup's sequences by species.
        by_species = {}
        unmapped = False
        for name, seq in seqs.items():
            if name not in species_set:
                unmapped = True
                break
            by_species.setdefault(name, []).append(seq)
        if unmapped:
            skipped_incomplete += 1
            continue

        if any(len(v) > 1 for v in by_species.values()):
            skipped_multicopy += 1
            continue
        if len(by_species) < min_species:
            skipped_incomplete += 1
            continue

        lengths = {len(v[0]) for v in by_species.values()}
        if len(lengths) != 1:
            # Not a rectangular alignment — should not happen, but never
            # silently corrupt the supermatrix coordinates.
            skipped_ragged += 1
            continue
        width = lengths.pop()

        for sp in species:
            if sp in by_species:
                blocks[sp].append(by_species[sp][0])
                present[sp] += 1
            else:
                blocks[sp].append('-' * width)
                n_gap_cells += 1
        partitions.append((og, offset + 1, offset + width))
        offset += width

    if len(partitions) < args.min_orthogroups:
        sys.exit(
            "ERROR: only %d usable single-copy orthogroup(s) found across %d species "
            "(minimum required: %d). A supermatrix cannot be built."
            % (len(partitions), len(species), args.min_orthogroups)
        )

    absent = [sp for sp in species if present[sp] == 0]
    if absent:
        sys.exit(
            "ERROR: %d species are in none of the %d orthogroups used, so the tree cannot "
            "place them: %s" % (len(absent), len(partitions), ', '.join(absent))
        )

    with open(args.out_fasta, 'w') as fh:
        for sp in species:
            fh.write('>%s\n' % sp)
            seq = ''.join(blocks[sp])
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + '\n')

    with open(args.out_partitions, 'w') as fh:
        for og, start, end in partitions:
            fh.write('%s, %s = %d-%d\n' % (args.model, og, start, end))

    print("Supermatrix built successfully")
    print("   Species:                 %d" % len(species))
    print("   Orthogroups used:        %d" % len(partitions))
    print("   Alignment length:        %d" % offset)
    print("   Skipped (multi-copy):    %d" % skipped_multicopy)
    print("   Skipped (incomplete):    %d" % skipped_incomplete)
    if skipped_ragged:
        print("   Skipped (ragged):        %d" % skipped_ragged)
    if n_gap_cells:
        total = len(partitions) * len(species)
        print("   Missing species x orthogroup cells (gaps): %d of %d (%.1f%%)"
              % (n_gap_cells, total, 100.0 * n_gap_cells / total))
        low = sorted(species, key=lambda sp: present[sp])[:5]
        print("   Lowest-occupancy species: %s" % ', '.join(
            "%s (%d/%d)" % (sp, present[sp], len(partitions)) for sp in low))
    print("   Alignment written to:    %s" % args.out_fasta)
    print("   Partitions written to:   %s" % args.out_partitions)

    sets = identical_sets(blocks)
    if sets:
        warning = identical_warning(sets, len(species), len(partitions), offset,
                                    args.min_occupancy, single_copy_counts(args.orthogroups))
        with open(args.out_warning, 'w') as fh:
            fh.write(warning + '\n')
        print('\n' + warning)


if __name__ == '__main__':
    main()
