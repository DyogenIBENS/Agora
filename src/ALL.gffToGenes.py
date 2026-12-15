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

      * identifier (-gffIDAttr, format '<feature type>.<attribute>'):
          - CDS.protein_id (default): protein_id of the CDS features of the
            chosen coding transcript (via -gffIDTranscript, default: the
            longest one, used by OMA/FastOMA and usually the one referenced in
            the gene trees);
          - gene.<attribute> (e.g. gene.Name, gene.ID, gene.gene_id): any
            attribute of the gene feature itself;
          - <transcript type>.<attribute> (e.g. mRNA.Name, mRNA.ID): any
            attribute of the chosen coding transcript's own feature;
          - CDS.<attribute> (e.g. CDS.gene_id): any attribute of the chosen
            coding transcript's CDS features.
        Feature type and attribute names are matched case-insensitively (e.g.
        CDS.protein_ID and gene.Name both work). -gffIDTranscript selects the
        coding transcript used for the per-transcript identifier sources
        (CDS.* and <transcript type>.*) and is ignored for gene.* sources.
      * identifier tagging (-speciesNameTag): the species token (the %s value
        substituted in the gene-list pattern, e.g. M1 or
        Acanthopagrus_schlegelii) can be prepended to every written identifier
        (-speciesNameTag=prefix, e.g. Acanthopagrus_schlegelii_KAM8729531.1)
        or appended (KAM8729531.1_Acanthopagrus_schlegelii), separated by a
        single '_'. Default 'none' (identifiers are left unchanged). Use this
        when the gene trees / orthology groups name the genes as
        <species>_<gene>. The tag is applied both to the written gene lists
        and to the identifiers used for the correspondence check, so the check
        still passes with such tagged reference identifiers.
      * coordinates (-gffCoordinates):
          - span of the shortest coding transcript (default);
          - span of the longest coding transcript (-gffCoordinates=longest);
          - span of the gene feature (-gffCoordinates=gene).

    Genes without any coding transcript (lncRNA, tRNA, pseudogene, ...) are
    not written, as AGORA gene lists are made of protein-coding genes only.

    Unless +strictIDCheck is given, identifiers that are present in the
    reference (gene trees / orthology groups) but absent from the GFF of the
    corresponding species are only reported (counts and examples per species);
    the conversion still succeeds. With +strictIDCheck, any such identifier
    makes the script exit with an error.

    The conversions of the different species are independent: with -nbThreads
    (default 1) they run in parallel in several processes, keeping exactly the
    same output.

    Usage:
        src/ALL.gffToGenes.py example/data/Species.nwk \
                example/data/testdata/GeneTreeForest.test.nhx \
                -IN.gffFiles=example/data/testdata/gff/test.%s.gff \
                -OUT.genesFiles=example/data/testdata/genes.ref/genes.%s.list

        src/ALL.gffToGenes.py example/data/Species.nwk \
                example/data/testdata/GeneTreeForest.test.nhx \
                -IN.gffFiles=example/data/testdata/gff/test.%s.gff \
                -OUT.genesFiles=example/data/testdata/genes.ref/genes.%s.list \
                -gffIDAttr=gene.Name -gffIDTranscript=shortest +strictIDCheck

        src/ALL.gffToGenes.py example/data/Species.nwk \
                example/data/testdata/orthologyGroups/orthologyGroups.%s.list \
                -IN.gffFiles=example/data/testdata/gff/test.%s.gff \
                -OUT.genesFiles=example/data/testdata/genes.ref/genes.%s.list
"""

import collections
import multiprocessing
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
     ("gffIDAttr", str, "CDS.protein_id"),
     ("gffIDTranscript", str, ["longest", "shortest"]),
     ("gffCoordinates", str, ["shortest", "longest", "gene"]),
     ("speciesNameTag", str, ["none", "prefix", "suffix"]),
     ("strictIDCheck", bool, False),
     ("nbThreads", int, 1)],
    __doc__)

# GFF3 reading
###############
TRANSCRIPT_FEATURES = {'mRNA', 'transcript', 'lnc_RNA', 'ncRNA', 'rRNA', 'tRNA',
                       'snoRNA', 'snRNA', 'miRNA', 'primary_transcript',
                       'pseudogenic_transcript', 'C_gene_segment', 'V_gene_segment',
                       'D_gene_segment', 'J_gene_segment'}

# Features that can provide the identifier (-gffIDAttr)
ID_FEATURE_TYPES = ('gene', 'CDS') + tuple(sorted(TRANSCRIPT_FEATURES))


def getAttr(attrs, name):
    """Value of an attribute, with a case-insensitive fallback on its name."""
    val = attrs.get(name)
    if val is not None:
        return val
    lower = name.lower()
    for (k, v) in attrs.items():
        if k.lower() == lower:
            return v
    return None


def collectAttrs(features, name):
    """Return the sorted set of values of attribute 'name' of CDS features.

    features is a list of (start, end, attrs) tuples. This is Python 3.5
    compatible (no walrus operator)."""
    return sorted({v for v in (getAttr(a, name) for (_, _, a) in features)
                   if v is not None})


def makeSpeciesTag(mode, token):
    """Return the tag function applied to one identifier by -speciesNameTag.

    mode is 'prefix' (token prepended), 'suffix' (token appended) or 'none'
    (identity). The token is the %s value substituted in the gene-list pattern.
    """
    if mode == 'prefix':
        return lambda identifier: token + '_' + identifier
    if mode == 'suffix':
        return lambda identifier: identifier + '_' + token
    return lambda identifier: identifier


def parseIdSelection(s):
    """Split and validate a -gffIDAttr value '<feature type>.<attribute>'."""
    if s.count('.') != 1:
        print("ERROR: invalid -gffIDAttr=%s: expected '<feature type>.<attribute>', "
              "e.g. CDS.protein_id, gene.Name or mRNA.ID" % s, file=sys.stderr)
        sys.exit(1)
    (ftype, attr) = s.split('.', 1)
    ft = next((t for t in ID_FEATURE_TYPES if t == ftype), None)
    if ft is None:
        ft = next((t for t in ID_FEATURE_TYPES if t.lower() == ftype.lower()), None)
    if ft is None:
        print("ERROR: unknown feature type '%s' in -gffIDAttr=%s; choices: gene, CDS, "
              "and the transcript features (%s)" % (ftype, s, ", ".join(ID_FEATURE_TYPES)),
              file=sys.stderr)
        sys.exit(1)
    if not attr:
        print("ERROR: missing attribute name in -gffIDAttr=%s" % s, file=sys.stderr)
        sys.exit(1)
    return (ft, attr)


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
      * transcripts: { transcript id: dict(gid, chrom, strand, start, end, attrs) }
      * cdses:       { transcript id: [ (start, end, attrs), ... ] }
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
            if txid in transcripts:
                cdses[txid].append((start, end, attrs))
            elif txid in genes:
                # CDS directly attached to the gene: make an implicit transcript
                tx = transcripts[txid] = dict(gid=txid, chrom=seqid, strand=strand,
                                              start=start, end=end, attrs=attrs)
                genes[txid]['txids'].append(txid)
                cdses[txid].append((start, end, attrs))
        elif ftype in TRANSCRIPT_FEATURES or 'transcript_id' in attrs:
            txid = attrs.get('ID') or attrs.get('transcript_id')
            parent = attrs.get('Parent') or attrs.get('gene_id')
            gid = parent.split(',')[0].strip() if parent else None
            if txid and gid and gid in genes:
                tx = transcripts.get(txid)
                if tx is None:
                    tx = transcripts[txid] = dict(gid=gid, chrom=seqid, strand=strand,
                                                  start=start, end=end, attrs=attrs)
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
def convertSpecies(gffPath, outPath, idType, idAttr, idTranscript, coordinates,
                   tag=lambda identifier: identifier):
    """Convert one GFF file into an AGORA gene list; return (rows, gffIds) where
    gffIds is the set of identifiers available in the file for the ID check.

    idType / idAttr come from -gffIDAttr '<feature type>.<attribute>'.
    coordinates is 'shortest' (default), 'longest' or 'gene'.
    tag is the -speciesNameTag function applied to every identifier."""
    with utils.myFile.openFile(gffPath, "r") as f:
        (genes, transcripts, cdses) = parseGff(f)
    rows = []
    gffIds = set()           # every value of the requested identifier in the file

    for gid in sorted(genes):
        g = genes[gid]

        # available identifiers for the ID check (gene-scoped source)
        if idType == 'gene':
            val = getAttr(g['attrs'], idAttr)
            if val:
                gffIds.add(val)

        # coding transcripts of the gene. A transcript is usable for the
        # identifier if it carries a value of the requested source
        coding = []            # (tx_start, tx_end, txid)
        for txid in g['txids']:
            cds = cdses.get(txid, [])
            if not cds:
                continue
            tx = transcripts[txid]
            hasId = True
            if idType == 'CDS':
                vals = collectAttrs(cds, idAttr)
                gffIds.update(vals)
                hasId = bool(vals)
            elif idType in TRANSCRIPT_FEATURES:
                val = getAttr(tx['attrs'], idAttr)
                if val:
                    gffIds.add(val)
                hasId = val is not None
            if hasId:
                coding.append((tx['start'], tx['end'], txid))

        if not coding:
            continue             # non-coding gene: not written (AGORA gene lists
                                 # contain protein-coding genes only)

        # identifier: attribute of the gene, or of the chosen transcript's
        # features (CDS or transcript)
        if idType == 'gene':
            identifier = getAttr(g['attrs'], idAttr)
        elif idType == 'CDS':
            (_, _, txid) = chooseTranscript(coding, idTranscript)
            vals = collectAttrs(cdses[txid], idAttr)
            identifier = vals[0] if vals else None
        else:
            (_, _, txid) = chooseTranscript(coding, idTranscript)
            identifier = getAttr(transcripts[txid]['attrs'], idAttr)
        if identifier is None:
            continue

        # coordinates: gene feature, or chosen transcript
        if coordinates == 'gene':
            (chrom, start, end) = (g['chrom'], g['start'], g['end'])
        else:
            (_, _, txid, ) = chooseTranscript(coding, coordinates)
            tx = transcripts[txid]
            (chrom, start, end) = (tx['chrom'], tx['start'], tx['end'])
        strand = '1' if g['strand'] == '+' else '-1'
        rows.append((chrom, start, end, strand, tag(identifier)))

    rows.sort(key=lambda r: (r[0], r[1], r[2], r[4]))
    with utils.myFile.openFile(outPath, "w") as f:
        for (chrom, start, end, strand, identifier) in rows:
            f.write("\t".join([chrom, str(start), str(end), strand, identifier]) + "\n")

    return (rows, {tag(x) for x in gffIds})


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


# Species conversion workers (parallelised with -nbThreads>1)
##############################################################
# The reference identifier sets are copied into module globals before the pool
# is created. With the 'fork' start method (the default on UNIX/Linux), the
# worker processes inherit them directly, so they do not have to be serialised
# into every job.
workerRefIds = {}
workerGlobalRef = set()
workerOgsMode = False


def convertSpeciesTask(job):
    """Convert one species (a single job of the parallel loop) and return the
    subset of the results needed by the main process for the per-species
    report and the total counts: (sp, name, len(rows), duplicate identifiers,
    number of written identifiers not referenced, identifiers also present in
    the global reference)."""
    (sp, name, gffPath, outPath, idType, idAttr, idTranscript, coordinates, tagMode) = job
    (rows, gffIds) = convertSpecies(gffPath, outPath, idType, idAttr,
                                    idTranscript, coordinates,
                                    makeSpeciesTag(tagMode, name))
    counts = collections.Counter(identifier for (_, _, _, _, identifier) in rows)
    duplicated = sorted({identifier for (identifier, c) in counts.items() if c > 1})
    ref = workerGlobalRef if workerOgsMode else workerRefIds.get(sp, set())
    extrasCount = len(set(identifier for (_, _, _, _, identifier) in rows).difference(ref))
    return (sp, name, len(rows), duplicated, extrasCount, gffIds & workerGlobalRef)


# Main
#######
phylTree = utils.myPhylTree.PhylogeneticTree(arguments["speciesTree"])
(perSpeciesRef, globalRef) = loadReferenceIds()
ogsMode = len(globalRef) > 0 and len(perSpeciesRef) == 0

# Worker context (used both sequentially and by the forked workers)
workerRefIds = perSpeciesRef
workerGlobalRef = globalRef
workerOgsMode = ogsMode

print("Conversion of GFF files into AGORA gene lists and identifier correspondence check")
print()

(gene_fname, gffIDAttr) = parseIdSelection(arguments["gffIDAttr"])

# One conversion job per species; the species are independent, so with
# -nbThreads>1 they are converted in parallel in a pool of processes
jobs = []
for sp in sorted(phylTree.listSpecies):
    name = phylTree.fileName[sp]
    jobs.append((sp, name,
                 arguments["IN.gffFiles"] % name,
                 arguments["OUT.genesFiles"] % name,
                 gene_fname, gffIDAttr,
                 arguments["gffIDTranscript"], arguments["gffCoordinates"],
                 arguments["speciesNameTag"]))

nbThreads = max(1, arguments["nbThreads"])
if nbThreads == 1:
    results = [convertSpeciesTask(job) for job in jobs]
else:
    pool = multiprocessing.Pool(nbThreads)
    try:
        # pool.map keeps the input order: the report lines are unchanged
        results = pool.map(convertSpeciesTask, jobs)
    finally:
        pool.close()
        pool.join()

allGffIds = set()
rowsCount = 0
extraCount = 0
for (sp, name, nRows, duplicated, nExtras, gffIdsRef) in results:
    allGffIds.update(gffIdsRef)
    rowsCount += nRows
    extraCount += nExtras

    # AGORA gene lists require unique identifiers: warn about duplicated ones
    if duplicated:
        print("       WARNING: %d output identifier(s) used by several genes "
              "(unique identifiers required): %s"
              % (len(duplicated), ", ".join(duplicated[:10])))

    ref = perSpeciesRef.get(sp, set())
    if ogsMode:
        print("%-4s %4d genes written" % (name, nRows))
    else:
        missing = sorted(ref.difference(gffIdsRef))
        print("%-4s %4d genes written   reference: %4d in trees, %4d found in the "
              "GFF, %3d missing" % (name, nRows, len(ref),
                                    len(ref) - len(missing), len(missing)))
        if missing:
            print("       missing reference identifier(s): %s" % ", ".join(missing[:10]))
    if nExtras:
        print("       (%d identifier(s) written but not referenced by any tree/OG)" % nExtras)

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
