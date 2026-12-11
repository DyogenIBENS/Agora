#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Generate a small deterministic test dataset for the GFF input of AGORA.

What is created (paths relative to the repository root):

  * example/data/testdata/gff/test.<species>.gff      5 GFF3 files (species M1..M5),
      ~110 genes each:
        - ~92 "placed" genes whose identifier (protein_id of the LONGEST
          transcript) is a leaf of example/data/testdata/GeneTreeForest.test.nhx
          (mirrors FastOMA, which is usually run on the longest transcript);
        - 8 extra "placed" genes referenced, through their gene Name, by the
          symbol forest example/data/testdata/GeneTreeForest.test-symbol.nhx;
        - ~10 orphan genes absent from every tree (protein-coding, lncRNA,
          tRNA, pseudogene) to check that AGORA is not disturbed by genes that
          are not in the trees.
      Several genes have several transcripts of contrasting length; a few have
      a longest transcript that overlaps the next gene while the shortest one
      does not (test of the -gffCoordinates=shortest / =gene options). The GFF
      lines are rich in attributes: ID, Name, gene_id, gene_name,
      transcript_id, protein_id, biotype, description...

  * example/data/testdata/GeneTreeForest.test.nhx  main forest, 93 reconciled
      gene trees in the NHX format expected by AGORA:
        - leaf names = identifier used in the GFF (protein_id of the longest
          transcript, or gene Name for the symbol forest),
        - [&&NHX:S=<species>:D=N] tag on every node, D=Y on duplicated nodes,
        - mixture of 1:1 families, families with gene losses, families with
          tandem / ancestral duplications, and mixed duplication+loss
          families.

  * example/data/testdata/GeneTreeForest.test-symbol.nhx  8 one-to-one trees
      whose leaves are the gene *symbols* (Name attribute), to test the
      -gffIDAttr=gene.Name option of the converter.

  * example/data/testdata/genes.ref/genes.%s.list  reference gene lists in the
      historical AGORA input format (chrom beg end strand ID, one line per
      protein-coding gene, coordinates of the SHORTEST transcript, ID = the
      identifier used in the main forest). The GFF conversion
      (ALL.gffToGenes.py with -gffIDAttr=protein_id -gffCoordinates=transcript
       -gffTranscript=shortest) must reproduce these files exactly.

    * example/data/testdata/orthologyGroups/orthologyGroups.%s.list  per-ancestor   
        

The dataset is deterministic for a given seed (default: 20271210).

Usage:
    python3 example/data/testdata/make_test_data.py [--seed N]
"""

import argparse
import collections
import copy
import os
import random
import sys

# Script located at <repo>/example/data/testdata/make_test_data.py
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

# Species tree (identical to AGORA's example/data/Species.nwk)
###############################################################################
SPECIES = ('M1', 'M2', 'M3', 'M4', 'M5')
SPECIES_TREE = {
    'A0': ['A1', 'A2'],
    'A1': ['A3', 'M3'],
    'A2': ['M4', 'M5'],
    'A3': ['M1', 'M2'],
}

CHROMOSOMES = {
    sp: ['chr1', 'chr2', 'chr3', 'scaffold_%s_4' % sp, 'scaffold_%s_5' % sp]
    for sp in SPECIES
}

# Identifiers
###############################################################################
_gid = collections.Counter()
_txn = collections.Counter()
_pro = collections.Counter()

def new_gid(sp):
    _gid[sp] += 1
    return '%sG%06d' % (sp, _gid[sp])

def new_txid(sp):
    _txn[sp] += 1
    return '%sT%06d' % (sp, _txn[sp])

def new_prot(sp, transcript_rank):
    _pro[sp] += 1
    # dotted version suffix, as in Ensembl-style protein identifiers
    return '%sP%06d.%d' % (sp, _pro[sp], transcript_rank)

# Gene model
###############################################################################
class Gene:
    """One gene in one species' GFF."""

    __slots__ = ('species', 'gid', 'symbol', 'forest', 'kind', 'otype',
                 'biotype', 'tree_id', 'chromosome', 'strand', 'start', 'end',
                 'transcripts')

    def __init__(self, species, gid, symbol, forest, kind, otype, biotype):
        self.species = species
        self.gid = gid                # e.g. M1G000001
        self.symbol = symbol          # 'gene-' + gid (used as the Name attribute)
        self.forest = forest          # 'main' | 'symbol' | 'orphan'
        self.kind = kind              # 'single'|'two_tx'|'multi_overlap'|... transcripts plan
        self.otype = otype            # 'cds'|'nc'|'trna'|'pseudo'
        self.biotype = biotype
        self.tree_id = None           # identifier used in the NHX forests
        self.chromosome = None
        self.strand = None
        self.start = None
        self.end = None
        self.transcripts = []         # list of transcript dicts

    @property
    def coding_transcripts(self):
        return [t for t in self.transcripts if t.get('prot')]

    def coords_transcript(self, criterion='shortest'):
        """Transcript used for the gene coordinates ('shortest'/'longest')."""
        coding = self.coding_transcripts
        if not coding:
            return None
        if criterion == 'longest':
            return max(coding, key=lambda t: (t['end'] - t['start'], t['id']))
        return min(coding, key=lambda t: (t['end'] - t['start'], t['id']))


def build_transcripts(gene):
    """Create the transcript plan of a gene (coords filled later by layout)."""
    if gene.otype == 'trna':
        return
    if gene.otype in ('nc', 'pseudo'):
        gene.transcripts = [dict(id=new_txid(gene.species), role='single')]
        return
    # protein-coding transcript roles ('long' carries the tree identifier)
    if gene.kind == 'single':
        roles = [('single', 1)]
    elif gene.kind == 'two_tx':
        roles = [('long', 1), ('short', 2)]
    elif gene.kind == 'multi_overlap':
        roles = [('short', 1), ('medium', 2), ('long', 3)]
    else:                                   # orphan_coding
        roles = [('single', 1)]
    gene.transcripts = [
        dict(id=new_txid(gene.species), role=role, prot=new_prot(gene.species, rank))
        for (role, rank) in roles
    ]
    # identifier used in the gene trees
    if gene.forest == 'symbol':
        gene.tree_id = gene.symbol
    elif gene.kind in ('single', 'orphan_coding'):
        gene.tree_id = gene.transcripts[0]['prot']
    else:
        long_tx = next(t for t in gene.transcripts if t['role'] == 'long')
        gene.tree_id = long_tx['prot']


def make_gene(species, forest, counter):
    """Create a protein-coding placed/orphan gene (deterministic plan)."""
    kind = 'single'
    if forest == 'main':
        c = counter[species]
        counter[species] += 1
        if c % 9 == 7:
            kind = 'two_tx'          # long + short transcripts
        elif c % 13 == 11:
            kind = 'multi_overlap'   # short / medium / long (long overlaps next gene)
    gid = new_gid(species)
    gene = Gene(species, gid, 'gene-%s' % gid, forest, kind, 'cds', 'protein_coding')
    build_transcripts(gene)
    REGISTRY[species].append(gene)
    return gene

# Gene-tree trees
###############################################################################
def make_node(sp, dup=False, children=None):
    return {'sp': sp, 'dup': dup, 'children': children, 'gene': None}

def species_shape():
    def rec(sp):
        if sp in SPECIES:
            return make_node(sp)
        return make_node(sp, children=[rec(c) for c in SPECIES_TREE[sp]])
    return rec('A0')

def is_leaf(n):
    return n['children'] is None

def prune_species(n, sp):
    """Remove the leaf 'sp' and collapse the resulting unary internal nodes."""
    if is_leaf(n):
        return None if n['sp'] == sp else n
    children = [c for c in (prune_species(c, sp) for c in n['children']) if c is not None]
    if len(children) == 1:
        return children[0]
    return make_node(n['sp'], n['dup'], children)

def find_leaf(n, sp):
    if is_leaf(n):
        return n if n['sp'] == sp else None
    for c in n['children']:
        found = find_leaf(c, sp)
        if found is not None:
            return found
    return None

def find_internal(n, sp):
    if is_leaf(n):
        return None
    if n['sp'] == sp:
        return n
    for c in n['children']:
        found = find_internal(c, sp)
        if found is not None:
            return found
    return None

def build_family(f, fid, counter):
    """Build the tree shape of one family, then create one gene per leaf."""
    root = species_shape()
    if f.get('loss'):
        root = prune_species(root, f['loss'])
    if f['kind'] == 'tandem':
        leaf = find_leaf(root, f['dup'])
        leaf['dup'] = True
        leaf['children'] = [make_node(f['dup']), make_node(f['dup'])]
    elif f['kind'] in ('ancdup', 'mixed'):
        clade = find_internal(root, f['clade'])
        clade['dup'] = True
        clade['children'] = [copy.deepcopy(clade), copy.deepcopy(clade)]
        for child in clade['children']:
            child['dup'] = False
    genes = []

    def name_leaves(n):
        if is_leaf(n):
            n['gene'] = make_gene(n['sp'], f.get('naming', 'main'), counter)
            genes.append(n['gene'])
        else:
            for c in n['children']:
                name_leaves(c)
    name_leaves(root)
    return root, genes

# NHX serialisation
###############################################################################
def letterpath(i):
    if i < 26:
        return chr(ord('a') + i)
    return letterpath(i // 26 - 1) + chr(ord('a') + i % 26)

def serialize(n, fid, path=''):
    if is_leaf(n):
        return '%s[&&NHX:S=%s:D=N]' % (n['gene'].tree_id, n['gene'].species)
    sub = []
    for i, c in enumerate(n['children']):
        p = (path + '.' + letterpath(i)) if path else letterpath(i)
        sub.append(serialize(c, fid, p))
    label = '%sAG%05d' % (n['sp'], fid) if not path else '%sAG%05d.%s' % (n['sp'], fid, path)
    return '(%s)%s[&&NHX:S=%s:D=%s]' % (','.join(sub), label, n['sp'],
                                        'Y' if n['dup'] else 'N')

def write_forest(path, families, label, counter):
    families_leaves = []
    with open(path, 'w') as fh:
        for i, f in enumerate(families):
            root, genes = build_family(f, i, counter)
            fh.write(serialize(root, i) + ';\n')
            families_leaves.append([(g.species, g.tree_id) for g in genes])
    print('  wrote %-44s %3d trees (%s)' %
          (os.path.relpath(path), len(families), label))
    return families_leaves

# Orphan genes (in the GFF, absent from every gene tree)
###############################################################################
def add_orphans(rng):
    plan = (['cds'] * 4 + ['nc'] * 2 + ['trna'] * 2 + ['pseudo'] * 2)
    for sp in SPECIES:
        shuffled = list(plan)
        rng.shuffle(shuffled)
        for otype in shuffled:
            if otype == 'cds':
                make_gene(sp, 'orphan', None)
            else:
                gid = new_gid(sp)
                gene = Gene(sp, gid, 'gene-%s' % gid, 'orphan', otype, otype,
                            {'nc': 'lnc_RNA', 'trna': 'tRNA', 'pseudo': 'pseudogene'}[otype])
                build_transcripts(gene)
                REGISTRY[sp].append(gene)

# Chromosome layout
###############################################################################
GENE_LEN = (3000, 30000)
GAP = (5000, 40000)

def layout(gene, nxt, rng):
    """Fill start/end/CDS coordinates of every transcript of one gene."""
    if gene.otype == 'trna':
        return
    if gene.otype in ('nc', 'pseudo'):
        gene.transcripts[0]['start'] = gene.start + 200
        gene.transcripts[0]['end'] = gene.end - 200
        return
    for t in gene.transcripts:
        role = t['role']
        if role == 'single':
            start, end = gene.start + 300, gene.end - 300
        elif role == 'long':
            start, end = gene.start + 200, gene.end - 100
        elif role == 'short':
            start, end = gene.start + 400, gene.start + int(0.30 * (gene.end - gene.start))
        elif role == 'medium':
            start, end = gene.start + 250, gene.end - 250
        if gene.kind == 'multi_overlap' and role == 'long' and nxt is not None:
            end = nxt.start + 800          # longest transcript overlaps the next gene
        t['start'], t['end'] = start, end
        t['cds_start'], t['cds_end'] = start + 100, end - 100

def assign_layout(all_genes, rng):
    for sp in SPECIES:
        genes = list(all_genes[sp])
        rng.shuffle(genes)
        chroms = CHROMOSOMES[sp]
        for i, g in enumerate(genes):
            if i % 10 >= 6:
                g.chromosome = chroms[3] if i % 10 == 6 else chroms[4]
            else:
                g.chromosome = chroms[(i // 4) % 3]
        for chrom in chroms:
            cg = sorted((g for g in genes if g.chromosome == chrom),
                        key=lambda g: (g.start is None, 0))  # order stable, coords set below
            cursor = 10000
            for i, g in enumerate(cg):
                g.start = cursor + rng.randint(*GAP)
                g.end = g.start + rng.randint(*GENE_LEN)
                if g.kind in ('two_tx', 'multi_overlap'):
                    g.end += int(0.4 * (g.end - g.start))
                cursor = g.end
            for i, g in enumerate(cg):
                nxt = cg[i + 1] if i + 1 < len(cg) else None
                layout(g, nxt, rng)

# GFF3 serialisation
###############################################################################
BIOTYPE = {
    'cds': 'protein_coding', 'nc': 'lnc_RNA', 'trna': 'tRNA', 'pseudo': 'pseudogene',
}
TRANSCRIPT_FTYPE = {
    'nc': 'lnc_RNA', 'trna': 'tRNA', 'pseudo': 'pseudogenic_transcript', 'cds': 'mRNA',
}

def attr(pairs):
    return ';'.join('%s=%s' % kv for kv in pairs if kv[1] is not None)

def gene_lines(g):
    lines = []
    strand = g.strand
    lines.append('\t'.join([
        g.chromosome, 'agoratest', 'gene', str(g.start), str(g.end), '.', strand, '.',
        attr([('ID', g.gid), ('Name', g.symbol), ('gene_id', g.gid),
              ('gene_name', g.symbol), ('biotype', BIOTYPE[g.otype]),
              ('description', 'test gene %s of %s (family %s)' %
                              (g.gid, g.species, g.forest))]),
    ]))
    for t in g.transcripts:
        ftype = TRANSCRIPT_FTYPE[g.otype]
        lines.append('\t'.join([
            g.chromosome, 'agoratest', ftype, str(t['start']), str(t['end']), '.',
            strand, '.',
            attr([('ID', t['id']), ('Parent', g.gid), ('Name', g.symbol),
                  ('transcript_id', t['id']), ('biotype', BIOTYPE[g.otype])]),
        ]))
        if 'prot' in t:
            cds_s, cds_e = t['cds_start'], t['cds_end']
            lines.append('\t'.join([
                g.chromosome, 'agoratest', 'CDS', str(cds_s), str(cds_e), '.', strand, '0',
                attr([('ID', 'cds-' + t['id']), ('Parent', t['id']),
                      ('protein_id', t['prot']), ('transcript_id', t['id']),
                      ('gene_id', g.gid)]),
            ]))
            if cds_s > t['start']:
                lines.append('\t'.join([
                    g.chromosome, 'agoratest', 'five_prime_UTR', str(t['start']),
                    str(cds_s - 1), '.', strand, '.', attr([('Parent', t['id'])]),
                ]))
            if cds_e < t['end']:
                lines.append('\t'.join([
                    g.chromosome, 'agoratest', 'three_prime_UTR', str(cds_e + 1),
                    str(t['end']), '.', strand, '.', attr([('Parent', t['id'])]),
                ]))
    return lines

def write_gffs(all_genes, gff_dir):
    for sp in SPECIES:
        lines = []
        for g in sorted(all_genes[sp], key=lambda g: (g.chromosome, g.start)):
            # mostly forward strand
            g.strand = '+' if (g.start // 100000) % 7 != 3 else '-'
            lines.extend(gene_lines(g))
        path = os.path.join(gff_dir, 'test.%s.gff' % sp)
        with open(path, 'w') as fh:
            fh.write('##gff-version 3\n')
            for line in lines:
                fh.write(line + '\n')
        print('  wrote %-44s %5d genes %5d lines' %
              (os.path.relpath(path), len(all_genes[sp]), len(lines)))

# Reference gene lists (historical AGORA format)
###############################################################################
def write_reference(all_genes, out_dir):
    for sp in SPECIES:
        rows = []
        for g in all_genes[sp]:
            t = g.coords_transcript('shortest')
            if t is None:
                continue                       # no protein-coding transcript -> dropped
            # the identifier used in the main forest, or the gene own
            # protein identifier when the gene is not in that forest
            name = g.tree_id if g.forest == 'main' else t['prot']
            strand = '1' if g.strand == '+' else '-1'
            rows.append((g.chromosome, t['start'], t['end'], strand, name))
        rows.sort(key=lambda r: (r[0], r[1], r[2], r[4]))
        path = os.path.join(out_dir, 'genes.%s.list' % sp)
        with open(path, 'w') as fh:
            for row in rows:
                fh.write('\t'.join(map(str, row)) + '\n')
        print('  wrote %-44s %4d genes' % (os.path.relpath(path), len(rows)))

# Orthology groups (one file per ancestor, derived from the main forest)
###############################################################################
def ancestor_descendants():
    """Map each ancestral node to the set of extant species below it."""
    descendants = {}

    def rec(node, acc):
        if node in SPECIES:
            acc.add(node)
        else:
            for c in SPECIES_TREE[node]:
                rec(c, acc)
    for anc in SPECIES_TREE:
        acc = set()
        rec(anc, acc)
        descendants[anc] = acc
    return descendants


def write_orthology_groups(families_leaves, out_dir):
    """For each ancestor, write the families of the main forest restricted to its
    extant species (same per-ancestor format as AGORA's example/data/orthologyGroups)."""
    descendants = ancestor_descendants()
    for anc in sorted(SPECIES_TREE):
        lines = []
        for family in families_leaves:
            tokens = sorted({tid for (sp, tid) in family if sp in descendants[anc]})
            if tokens:
                lines.append(' '.join(tokens))
        path = os.path.join(out_dir, 'orthologyGroups.%s.list' % anc)
        with open(path, 'w') as fh:
            fh.write('\n'.join(lines) + ('\n' if lines else ''))
        print('  wrote %-44s %4d families' % (os.path.relpath(path), len(lines)))

# Consistency checks
###############################################################################
def check_consistency(all_genes):
    """Check that every forest leaf is present in the corresponding GFF."""
    problems = []
    for sp in SPECIES:
        by_prot, by_name = {}, {}
        for g in all_genes[sp]:
            for t in g.coding_transcripts:
                by_prot[t['prot']] = g
            by_name[g.symbol] = g
        for g in all_genes[sp]:
            if g.forest == 'main' and g.tree_id not in by_prot:
                problems.append('%s %s (main forest) not a protein_id' % (sp, g.tree_id))
            if g.forest == 'symbol' and g.tree_id != g.symbol:
                problems.append('%s %s (symbol forest) not the gene symbol' % (sp, g.tree_id))
    if problems:
        for p in problems:
            print('  FAIL:', p, file=sys.stderr)
        sys.exit(1)
    print('  consistency check: OK (every forest leaf has a matching GFF feature)')

# Main
###############################################################################
def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--seed', type=int, default=20271210)
    args = parser.parse_args()
    rng = random.Random(args.seed)

    gff_dir = os.path.join(REPO_ROOT, 'example', 'data', 'testdata','gff')
    ref_dir = os.path.join(REPO_ROOT, 'example', 'data', 'testdata', 'genes.ref')
    og_dir = os.path.join(REPO_ROOT, 'example', 'data', 'testdata', 'orthologyGroups')
    forest_main = os.path.join(REPO_ROOT, 'example', 'data', 'testdata', 'GeneTreeForest.test.nhx')
    forest_symbol = os.path.join(REPO_ROOT, 'example', 'data', 'testdata', 'GeneTreeForest.test-symbol.nhx')

    for d in (gff_dir, ref_dir, og_dir):
        os.makedirs(d, exist_ok=True)

    main_families = []
    for i in range(40):
        main_families.append(dict(kind='one_to_one'))
    for i in range(25):
        main_families.append(dict(kind='loss', loss=SPECIES[i % 5]))
    for i in range(12):
        main_families.append(dict(kind='tandem', dup=SPECIES[(2 * i + 1) % 5]))
    for i in range(10):
        main_families.append(dict(kind='ancdup', clade='A3' if i < 6 else 'A2'))
    for i in range(6):
        main_families.append(dict(kind='mixed', clade='A3', loss=SPECIES[3 + (i % 2)]))
    symbol_families = [dict(kind='one_to_one', naming='symbol') for _ in range(8)]

    counter = collections.Counter()
    print('1. Building the gene-tree forests ...')
    main_leaves = write_forest(forest_main, main_families, 'protein-identifier leaves', counter)
    write_forest(forest_symbol, symbol_families, 'gene-symbol leaves', counter)

    print('2. Adding orphan genes (absent from every tree) ...')
    add_orphans(rng)

    # All genes created above were registered in REGISTRY as a side effect.
    all_genes = dict(REGISTRY)

    print('3. Laying out genes on chromosomes (transcripts, overlaps) ...')
    assign_layout(all_genes, rng)

    print('4. Writing GFF3 files ...')
    write_gffs(all_genes, gff_dir)

    print('5. Writing reference gene lists (historical AGORA format) ...')
    write_reference(all_genes, ref_dir)

    print('6. Writing per-ancestor orthology groups (from the main forest) ...')
    write_orthology_groups(main_leaves, og_dir)

    print('7. Consistency check ...')
    check_consistency(all_genes)

    print('\nDone. Genes per species:')
    print('  %-6s %6s %8s %8s' % ('species', 'main', 'symbol', 'total'))
    for sp in SPECIES:
        main_n = sum(1 for g in all_genes[sp] if g.forest == 'main')
        sym_n = sum(1 for g in all_genes[sp] if g.forest == 'symbol')
        print('  %-6s %6d %8d %8d' %
              (sp, main_n, sym_n, len(all_genes[sp])))
    return 0


# Global registry so build_family/name_leaves can record created genes.
REGISTRY = collections.defaultdict(list)

if __name__ == '__main__':
    sys.exit(main())
