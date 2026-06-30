#!/usr/bin/env python3

import sys

cogs=[]
for line in sys.stdin:
        line=line.strip()
        protein_id, cog_id, evalue = line.split()
        cog_id = cog_id.split(".")[0]
        if float(evalue) < 0.05:
            cogs.append(cog_id)

gfile_id = sys.argv[1].split("/")[-1]   

print("%s\t%s" % (gfile_id,"\t".join(cogs)))

