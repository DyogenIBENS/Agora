#! /usr/bin/env python
# -*- coding: utf-8 -*-
# AGORA v3.1
# python 3.5
# Copyright © 2006-2022 IBENS/Dyogen, 2020-2021 EMBL-European Bioinformatics Institute, 2021-2022 Genome Research Ltd : Matthieu MUFFATO, Alexandra LOUIS, Thi Thuy Nga NGUYEN, Hugues ROEST CROLLIUS
# mail : agora@bio.ens.psl.eu
# This is free software; you may copy, modify and/or distribute this work under the terms of the GNU General Public License, version 3 or later and the CeCiLL v2 license in France

"""
    Convert GFF3 annotation files into AGORA gene lists (5-column format:
    chromosome <TAB> beginning <TAB> end <TAB> strand(+1/-1) <TAB> identifier),
    and check the correspondence between the identifiers used in the gene
    trees (or orthology groups) and those found in the GFF files.

    The identifier and the coordinates of one gene are chosen independently:

      * identifier (-gffIDAttr / -gffIDTranscript):
          - protein_id of the CDS of the longest coding transcript
            (default, this is the transcript used by OMA/FastOMA and, usually,
            the one referenced in the gene trees);
          - protein_id of the CDS of the shortest coding transcript
            (-gffIDTranscript=shortest);
          - any attribute of the gene feature itself (-gffIDAttr=Name,
            -gffIDAttr=gene_id, ...).
      * coordinates (-gffCoordinates / -gffTranscript):
          - span of the shortest coding transcript (default);
          - span of the longest coding transcript (-gffTranscript=longest);
          - span of the gene feature (-gffCoordinates=gene).

    Genes without any coding transcript (lncRNA, tRNA, pseudogene, ...) are
    not written, as AGORA gene lists are made of protein-coding genes only.

    Unless +strictIDCheck is given, identifiers that are present in the
    reference (gene trees / orthology groups) but absent from the GFF of the
    corresponding species are only reported (counts and examples per species);
    the conversion still succeeds. With +strictIDCheck, any such identifier
    makes the script exit with an error.

    Usage:
        src/ALL.gffToGenes.py example/data/Species.nwk \
                example/data/GeneTreeForest.test.nhx \
                -IN.gffFiles=example/data/gff/test.%s.gff \
                -OUT.genesFiles=example/data/testdata/genes.ref/genes.%s.list

        src/ALL.gffToGenes.py example/data/Species.nwk \
                example/data/GeneTreeForest.test.nhx \
                -IN.gffFiles=example/data/gff/test.%s.gff \
                -OUT.genesFiles=example/data/testdata/genes.ref/genes.%s.list \
                -gffIDAttr=Name -gffIDTranscript=shortest +strictIDCheck

        src/ALL.gffToGenes.py example/data/Species.nwk \
                example/data/orthologyGroups/orthologyGroups.%s.list.bz2 \
                -IN.gffFiles=example/data/gff/test.%s.gff \
                -OUT.genesFiles=example/data/testdata/genes.ref/genes.%s.list
"""

import collections
import sys

import utils.myFile
import utils.myPhylTree
import utils.myProteinTree
import utils.myTools

# Arguments
###########
arguments = utils.myTools.checkArgs(
    [("speciesTree", utils.myTools.FileArgChecker), ("geneTrees|orthologyGroups", utils.myTools.FileOrPatternArgChecker)],
    [("IN.gffFiles", str, ""),
     ("OUT.genesFiles", str, ""),
     ("gffIDAttr", str, ["protein_id", "Name", "gene_id", "ID"]),
     ("gffIDTranscript", str, ["longest", "shortest"]),
     ("gffCoordinates", str, ["transcript", "gene"]),
     ("gffTranscript", str, ["shortest", "longest"]),
     ("strictIDCheck", bool, False)],
    __doc__)

# GFF3 reading
###############
TRANSCRIPT_FEATURES = {'mRNA', 'transcript', 'lnc_RNA', 'ncRNA', 'rRNA', 'tRNA',
                       'snoRNA', 'snRNA', 'miRNA', 'primary_transcript',
                       'pseudogenic_transcript', 'C_gene_segment', 'V_gene_segment',
                       'D_gene_segment', 'J_gene_segment'}


def parseGffAttributes(s):
    """Return the GFF3 attributes of one feature as a dict (first value of each key)."""
    attrs = {}
    for item in s.split(';'):
        item = item.strip()
        if not item or '=' not in item:
            continue
        (key, value) = item.split('=', 1)
        key = key.strip()
        value = value.strip().strip('"').strip("'")
        if key and value:
            attrs.setdefault(key, value.split(',')[0].strip())
    return attrs


def parseGff(f):
    """Read one GFF3 file.

    Return (genes, transcripts, cdses):
      * genes:       { gene id: dict(chrom, strand, start, end, attrs, txids) }
      * transcripts: { transcript id: dict(gid, chrom, strand, start, end) }
      * cdses:       { transcript id: [ (start, end, protein_id), ... ] }
    """
    genes = {}
    transcripts = {}
    cdses = collections.defaultdict(list)

    for line in f:
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        parts = line.split('\t')
        if len(parts) < 9:
            continue
        (seqid, _, ftype, start, end, _, strand, _, rest) = parts[:9]
        try:
            (start, end) = (int(start), int(end))
        except ValueError:
            continue
        attrs = parseGffAttributes(rest)

        if ftype == 'gene':
            gid = attrs.get('ID') or attrs.get('gene_id')
            if gid:
                g = genes.get(gid)
                if g is None:
                    g = genes[gid] = dict(chrom=seqid, strand=strand, start=start, end=end,
                                          attrs=attrs, txids=[])
        elif ftype == 'CDS':
            txid = (attrs.get('Parent') or attrs.get('transcript_id') or '').split(',')[0].strip()
            prot = attrs.get('protein_id')
            if txid in transcripts:
                cdses[txid].append((start, end, prot))
            elif txid in genes:
                # CDS directly attached to the gene: make an implicit transcript
                tx = transcripts[txid] = dict(gid=txid, chrom=seqid, strand=strand,
                                              start=start, end=end)
                genes[txid]['txids'].append(txid)
                cdses[txid].append((start, end, prot))
        elif ftype in TRANSCRIPT_FEATURES or 'transcript_id' in attrs:
            txid = attrs.get('ID') or attrs.get('transcript_id')
            parent = attrs.get('Parent') or attrs.get('gene_id')
            gid = parent.split(',')[0].strip() if parent else None
            if txid and gid and gid in genes:
                tx = transcripts.get(txid)
                if tx is None:
                    tx = transcripts[txid] = dict(gid=gid, chrom=seqid, strand=strand,
                                                  start=start, end=end)
                    genes[gid]['txids'].append(txid)
                else:
                    tx['start'] = min(tx['start'], start)
                    tx['end'] = max(tx['end'], end)
    return (genes, transcripts, cdses)


def chooseTranscript(txs, criterion):
    """Select the shortest or the longest coding transcript.

    txs: list of (start, end, id); criterion: 'shortest' or 'longest'.
    """
    key = lambda x: (x[1] - x[0], x[2])
    return (min if criterion == 'shortest' else max)(txs, key=key)


# Conversion of one species
############################
def convertSpecies(gffPath, outPath, idAttr, idTranscript, coordinates, coordTranscript):
    """Convert one GFF file into an AGORA gene list; return (rows, gffIds) where
    gffIds is the set of identifiers available in the file for the ID check."""
    with utils.myFile.openFile(gffPath, "r") as f:
        (genes, transcripts, cdses) = parseGff(f)

    rows = []
    proteinIds = set()           # every protein_id found in the file (for the ID check)
    geneAttrIds = set()          # every value of idAttr found on a gene feature (ID check)

    for gid in sorted(genes):
        g = genes[gid]
        if idAttr != 'protein_id':
            val = g['attrs'].get(idAttr)
            if val:
                geneAttrIds.add(val)

        # coding transcripts of the gene, with their CDS protein id(s)
        coding = []
        for txid in g['txids']:
            cds = cdses.get(txid, [])
            if not cds:
                continue
            prots = sorted(set(p for (_, _, p) in cds if p))
            proteinIds.update(prots)
            if prots:
                tx = transcripts[txid]
                coding.append((tx['start'], tx['end'], txid, prots))

        if not coding:
            continue             # non-coding gene: not written (AGORA gene lists
                                 # contain protein-coding genes only)

        # identifier: attribute of the gene, or protein_id of the chosen transcript
        if idAttr == 'protein_id':
            (_, _, _, prots) = chooseTranscript(coding, idTranscript)
            identifier = prots[0]
        else:
            identifier = g['attrs'].get(idAttr)
        if identifier is None:
            continue

        # coordinates: gene feature, or chosen transcript
        if coordinates == 'gene':
            (chrom, start, end) = (g['chrom'], g['start'], g['end'])
        else:
            (_, _, txid, _) = chooseTranscript(coding, coordTranscript)
            tx = transcripts[txid]
            (chrom, start, end) = (tx['chrom'], tx['start'], tx['end'])
        strand = '1' if g['strand'] == '+' else '-1'
        rows.append((chrom, start, end, strand, identifier))

    rows.sort(key=lambda r: (r[0], r[1], r[2], r[4]))
    with utils.myFile.openFile(outPath, "w") as f:
        for (chrom, start, end, strand, identifier) in rows:
            f.write("\t".join([chrom, str(start), str(end), strand, identifier]) + "\n")

    return (rows, proteinIds if idAttr == 'protein_id' else geneAttrIds)


# Reference identifiers (gene trees / orthology groups)
########################################################
def loadReferenceIds():
    """Gather the reference identifiers.

    * Gene trees (a single forest file): returns one set of leaf identifiers
      per species (the species of each leaf is read from the NHX annotations).
    * Orthology groups (a per-ancestor pattern of files): returns the whole set
      of gene tokens; the tokens are not attached to a species, so the
      correspondence check is then done against the union of all the GFFs.
    """
    perSpeciesRef = collections.defaultdict(set)
    globalRef = set()
    forest = arguments["geneTrees|orthologyGroups"]

    if "%s" not in forest:
        print("Loading the gene trees to collect their identifiers ...", file=sys.stderr)

        def collectLeaves(tree, node):
            if node in tree.data:
                for (g, _) in tree.data[node]:
                    collectLeaves(tree, g)
            elif ('gene_name' in tree.info[node]) and ('taxon_name' in tree.info[node]):
                perSpeciesRef[tree.info[node]['taxon_name']].add(tree.info[node]['gene_name'])

        for tree in utils.myProteinTree.loadTree(forest):
            collectLeaves(tree, tree.root)
        for ids in perSpeciesRef.values():
            globalRef.update(ids)
    else:
        print("Loading the orthology groups to collect their gene tokens ...", file=sys.stderr)
        for anc in sorted(phylTree.listAncestr):
            name = phylTree.fileName[anc]
            with utils.myFile.openFile(forest % name, "r") as f:
                for line in f:
                    globalRef.update(line.split())
    return (perSpeciesRef, globalRef)


# Main
#######
phylTree = utils.myPhylTree.PhylogeneticTree(arguments["speciesTree"])
(perSpeciesRef, globalRef) = loadReferenceIds()
ogsMode = len(globalRef) > 0 and len(perSpeciesRef) == 0

allGffIds = set()
rowsCount = 0
extraCount = 0

print("Conversion of GFF files into AGORA gene lists and identifier correspondence check")
print()

for sp in sorted(phylTree.listSpecies):
    name = phylTree.fileName[sp]
    gffPath = arguments["IN.gffFiles"] % name
    outPath = arguments["OUT.genesFiles"] % name

    (rows, gffIds) = convertSpecies(gffPath, outPath, arguments["gffIDAttr"],
                                    arguments["gffIDTranscript"], arguments["gffCoordinates"],
                                    arguments["gffTranscript"])
    allGffIds.update(gffIds)

    ref = perSpeciesRef.get(sp, set())
    extras = sorted(set(identifier for (_, _, _, _, identifier) in rows)
                    .difference(ref if not ogsMode else globalRef))
    rowsCount += len(rows)
    extraCount += len(extras)

    if ogsMode:
        print("%-4s %4d genes written" % (name, len(rows)))
    else:
        missing = sorted(ref.difference(gffIds))
        print("%-4s %4d genes written   reference: %4d in trees, %4d found in the "
              "GFF, %3d missing" % (name, len(rows), len(ref),
                                    len(ref) - len(missing), len(missing)))
        if missing:
            print("       missing reference identifier(s): %s" % ", ".join(missing[:10]))
    if extras:
        print("       (%d identifier(s) written but not referenced by any tree/OG)" % len(extras))

if ogsMode:
    missings = sorted(globalRef.difference(allGffIds))
    print()
    print("Total: %d reference identifiers in the orthology groups, %d found in the "
          "GFFs, %d missing; %d genes written" % (len(globalRef),
                                                  len(globalRef) - len(missings),
                                                  len(missings), rowsCount))
    print("(%d written identifiers not referenced by any orthology group - "
          "expected e.g. for orphans)" % extraCount)
else:
    missings = sorted(globalRef.difference(allGffIds))
    totalRef = len(globalRef)
    totalFound = len(globalRef) - len(missings)
    print()
    print("Total: %d reference identifiers, %d found in the GFFs, %d missing; "
          "%d genes written" % (totalRef, totalFound, len(missings), rowsCount))
    print("(%d written identifiers not referenced by any tree/OG - expected e.g. for orphans)" % extraCount)

# The only error condition is a reference identifier absent from the GFFs
if missings:
    msg = "%d reference identifier(s) (tree/OG) not found in the corresponding GFF: %s" \
          % (len(missings), ", ".join(missings[:20]))
    if arguments["strictIDCheck"]:
        print("ERROR: " + msg, file=sys.stderr)
        sys.exit(1)
    else:
        print()
        print("WARNING: " + msg + " (use -strictIDCheck to turn this into an error)")

sys.exit(0)
