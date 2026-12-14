#! /usr/bin/env python
# -*- coding: utf-8 -*-
# AGORA v3.1
# python 3.5
# Copyright © 2006-2022 IBENS/Dyogen, 2020-2021 EMBL-European Bioinformatics Institute, 2021-2022 Genome Research Ltd : Matthieu MUFFATO, Alexandra LOUIS, Thi Thuy Nga NGUYEN, Hugues ROEST CROLLIUS
# mail : agora@bio.ens.psl.eu
# This is free software; you may copy, modify and/or distribute this work under the terms of the GNU General Public License, version 3 or later and the CeCiLL v2 license in France

__doc__ = """
    Add the species name as a prefix or a suffix to every identifier (5th
    column) of AGORA gene list file(s). The species name is the %s value
    substituted in the gene-list pattern (e.g. M1, Acanthopagrus_schlegelii).

    This is used when the identifiers found in the gene trees / orthology
    groups are tagged with the species name, e.g. Acanthopagrus_schlegelii_
    KAM8729531.1, while the gene lists themselves only carry the bare
    identifier (KAM8729531.1). The corresponding option of ALL.gffToGenes.py
    (-speciesNameTag) does the same for the identifiers extracted from GFF
    files.

    Usage:
        src/ALL.addSpeciesNameTag.py example/data/Species.nwk \
                -IN.genesFiles=example/data/genes/genes.%s.list.bz2 \
                -OUT.genesFiles=results/genes/genes.%s.list.bz2 \
                -speciesNameTag=prefix

    The separator is always a single underscore.
"""

import sys

import utils.myFile
import utils.myPhylTree
import utils.myTools

# Arguments
###########

arguments = utils.myTools.checkArgs(
    [("speciesTree", utils.myTools.FileArgChecker)],
    [("IN.genesFiles", str, ""),
     ("OUT.genesFiles", str, ""),
     ("speciesNameTag", str, ["none", "prefix", "suffix"])],
    __doc__
)

phylTree = utils.myPhylTree.PhylogeneticTree(arguments["speciesTree"])
mode = arguments["speciesNameTag"]

for sp in sorted(phylTree.listSpecies):
    name = phylTree.fileName[sp]
    inputPath = arguments["IN.genesFiles"] % name
    outputPath = arguments["OUT.genesFiles"] % name
    n = 0
    with utils.myFile.openFile(inputPath, "r") as fi, \
         utils.myFile.openFile(outputPath, "w") as fo:
        for line in fi:
            n += 1
            t = line.rstrip("\r\n").split("\t")
            if len(t) < 5:
                # malformed or blank line: keep as is
                fo.write(line)
                continue
            identifier = t[4]
            if mode == 'prefix':
                t[4] = name + "_" + identifier
            elif mode == 'suffix':
                t[4] = identifier + "_" + name
            print(*t, sep="\t", file=fo)
    print("%-4s %d identifiers tagged" % (name, n), file=sys.stderr)

sys.exit(0)
