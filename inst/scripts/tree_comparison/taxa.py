"""Rank, name, species and genus ancestors for taxids (one per line in argv[1]).
Writes TSV to argv[2]. Ids taxoniq doesn't know (merged or deleted) get status 'missing';
any other error stops, and so does a missing share above 5%."""
import sys
import taxoniq

ids = sorted({l.strip() for l in open(sys.argv[1]) if l.strip() and l.strip() != "NA"})
missing = 0
with open(sys.argv[2], "w") as out:
    out.write("taxid\tstatus\trank\tname\tspecies\tgenus\tfamily\n")
    for s in ids:
        try:
            t = taxoniq.Taxon(int(s))
            lin = {a.rank.name: a.tax_id for a in t.ranked_lineage}
            out.write("\t".join([s, "ok", t.rank.name, t.scientific_name,
                                 str(lin.get("species", "")), str(lin.get("genus", "")),
                                 str(lin.get("family", ""))]) + "\n")
        except KeyError:
            missing += 1
            out.write(f"{s}\tmissing\t\t\t\t\t\n")
if missing > 0.05 * len(ids):
    sys.exit(f"{missing} of {len(ids)} taxids not found; check the taxoniq install")
print(f"{missing} of {len(ids)} taxids not found (merged or deleted)")
