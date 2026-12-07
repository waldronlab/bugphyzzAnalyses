"""Rank, name, species and genus ancestors for taxids (one per line in argv[1]).
Writes TSV to argv[2]. Unknown/merged ids get status 'missing'."""
import sys
import taxoniq

ids = sorted({l.strip() for l in open(sys.argv[1]) if l.strip() and l.strip() != "NA"})
with open(sys.argv[2], "w") as out:
    out.write("taxid\tstatus\trank\tname\tspecies\tgenus\tfamily\n")
    for s in ids:
        try:
            t = taxoniq.Taxon(int(s))
            lin = {a.rank.name: a.tax_id for a in t.ranked_lineage}
            out.write("\t".join([s, "ok", t.rank.name, t.scientific_name,
                                 str(lin.get("species", "")), str(lin.get("genus", "")),
                                 str(lin.get("family", ""))]) + "\n")
        except Exception:
            out.write(f"{s}\tmissing\t\t\t\t\t\n")
