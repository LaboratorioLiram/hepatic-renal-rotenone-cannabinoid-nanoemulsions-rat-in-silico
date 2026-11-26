# -*- coding: utf-8 -*-
"""02 - Downloads the structures (mmCIF), splits receptor and reference ligand and CHECKS each one:
   organism of the main chain, chemical name of the ligand and number of residues contacting it."""
import os, sys, json, numpy as np, requests, gemmi
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT, TARGETS, JUNK, NEIGH

RAW = os.path.join(ROOT, "receptors", "raw"); REC = os.path.join(ROOT, "receptors"); LIG = os.path.join(ROOT, "ligands")
GQL = """query($id:String!){entry(entry_id:$id){struct{title} rcsb_entry_info{resolution_combined}
polymer_entities{rcsb_polymer_entity{pdbx_description} rcsb_entity_source_organism{ncbi_scientific_name}
rcsb_polymer_entity_container_identifiers{auth_asym_ids uniprot_ids}}
nonpolymer_entities{pdbx_entity_nonpoly{comp_id name}}}}"""

def fetch(pdb):
    p = os.path.join(RAW, f"{pdb}.cif")
    if not os.path.exists(p):
        r = requests.get(f"https://files.rcsb.org/download/{pdb}.cif", timeout=180); r.raise_for_status(); open(p, "wb").write(r.content)
    return p

def rcsb(pdb):
    return requests.post("https://data.rcsb.org/graphql", json={"query": GQL, "variables": {"id": pdb}}, timeout=90).json()["data"]["entry"]

audit, problems = [], []
for t in TARGETS:
    pdb, ref = t["pdb"], t["ref"]
    meta = rcsb(pdb)
    ent = {}
    for p in meta["polymer_entities"]:
        orgs = [o["ncbi_scientific_name"] for o in (p["rcsb_entity_source_organism"] or [])]
        for ch in p["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]:
            ent[ch] = (p["rcsb_polymer_entity"]["pdbx_description"], orgs, p["rcsb_polymer_entity_container_identifiers"].get("uniprot_ids") or [])
    lignames = {n["pdbx_entity_nonpoly"]["comp_id"]: n["pdbx_entity_nonpoly"]["name"] for n in (meta["nonpolymer_entities"] or [])}

    st = gemmi.read_structure(fetch(pdb)); st.setup_entities(); st.remove_alternative_conformations(); st.remove_hydrogens()
    model = st[0]
    # --- reference ligand ---
    found = None
    for c in model:
        for r in c:
            if r.name == ref and (t["chain"] is None or c.name == t["chain"]):
                found = (c.name, r); break
        if found: break
    if not found:
        problems.append(f"{t['gene']}: ligand {ref} NOT found in chain {t['chain']}"); continue
    ch_use, refres = found
    xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in refres])
    with open(os.path.join(LIG, f"ref_{t['gene']}_{ref}.pdb"), "w") as fh:
        for i, a in enumerate(refres, 1):
            fh.write("HETATM%5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n" % (i, a.name[:4], ref, 1, a.pos.x, a.pos.y, a.pos.z, a.element.name.upper()))
    # --- receptor chains: the ligand's chain + any protein chain within <= NEIGH A ---
    ns = gemmi.NeighborSearch(model, st.cell, 6).populate()
    chains_use = [ch_use]
    for a in refres:
        for mk in ns.find_atoms(a.pos, "\0", radius=NEIGH):
            cra = mk.to_cra(model); info = gemmi.find_tabulated_residue(cra.residue.name)
            if info and info.is_amino_acid() and cra.chain.name not in chains_use: chains_use.append(cra.chain.name)
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    if len(chains_use) > len(letters): problems.append(f"{t['gene']}: {len(chains_use)} chains > 26"); continue
    cmap = {c: letters[i] for i, c in enumerate(chains_use)}
    keep = set(t["cof"]); n = 0; resn = 0
    with open(os.path.join(REC, f"{t['gene']}_rec.pdb"), "w") as fh:
        for c in model:
            if c.name not in cmap: continue
            for r in c:
                info = gemmi.find_tabulated_residue(r.name); is_aa = bool(info and info.is_amino_acid())
                if not (is_aa or (r.name in keep and c.name == ch_use)): continue
                if r.name in JUNK and r.name not in keep: continue
                resn += is_aa
                for a in r:
                    n += 1
                    fh.write("%s%5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n" % ("ATOM  " if is_aa else "HETATM", n % 100000, a.name[:4], r.name[:3], cmap[c.name], r.seqid.num, a.pos.x, a.pos.y, a.pos.z, a.element.name.upper()))
        fh.write("END\n")
    json.dump({cmap[c]: dict(auth_chain=c, desc=ent.get(c, ("?", [], []))[0], organism=ent.get(c, ("?", [], []))[1], uniprot=ent.get(c, ("?", [], []))[2], main=(c == ch_use)) for c in chains_use},
              open(os.path.join(REC, f"{t['gene']}_chains.json"), "w"), indent=1)
    # --- CONFERENCIAS ---
    main_desc, main_org, main_uni = ent.get(ch_use, ("?", [], []))
    org_ok = t["org"] in main_org
    # residues of the main chain within <= 4.5 A of the ligand
    near = set()
    for a in refres:
        for mk in ns.find_atoms(a.pos, "\0", radius=4.5):
            cra = mk.to_cra(model); info = gemmi.find_tabulated_residue(cra.residue.name)
            if info and info.is_amino_acid(): near.add((cra.chain.name, cra.residue.seqid.num))
    cof_ok = all(any(r.name == c for r in model[ch_use]) for c in t["cof"])
    row = dict(gene=t["gene"], pdb=pdb, title=meta["struct"]["title"][:70], resolution=meta["rcsb_entry_info"]["resolution_combined"],
               ligand_chain=ch_use, protein_cadeia=main_desc[:45], chain_organism="|".join(main_org), expected_organism=t["org"], organism_ok=org_ok,
               chain_uniprot=",".join(main_uni), ligand=ref, ligand_name=lignames.get(ref, "?")[:50], ligand_atoms=len(refres),
               receptor_chains=len(chains_use), receptor_residues=resn, residues_within_4p5A=len(near), cofactors_ok=cof_ok)
    audit.append(row)
    flag = []
    if not org_ok: flag.append("ORGANISM MISMATCH")
    if len(near) < 8: flag.append("FEW CONTACTS (%d)" % len(near))
    if not cof_ok: flag.append("COFACTOR MISSING")
    if len(refres) < 8: flag.append("SMALL LIGAND")
    if flag: problems.append(f"{t['gene']}: " + "; ".join(flag))
    print(f"{t['gene']:14s} {pdb} {row['resolution']} | {main_desc[:34]:34s} [{'|'.join(main_org)[:22]}] ch{ch_use} | {ref}={lignames.get(ref,'?')[:26]:26s} {len(refres):3d}at | rec {len(chains_use)}ch {resn:4d}aa | {len(near)} res<=4.5A {' <<< '+'; '.join(flag) if flag else 'OK'}")

import csv
with open(os.path.join(ROOT, "results", "structure_audit.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(audit[0])); w.writeheader(); w.writerows(audit)
print("\nPROBLEMAS:" if problems else "\nTodas as estruturas passaram nas conferencias.")
for p in problems: print("  -", p)
