# -*- coding: utf-8 -*-
"""16 - Cytoscape (CyREST/py4cytoscape): STRING network of the study genes, colour and B&W styles; Figure S2 + .cys session"""
import os, sys, time, shutil, tempfile, json
import pandas as pd, py4cytoscape as p4c
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cfg import ROOT
from s12_figs_network_admet import CLASS, CC, CB
RES = os.path.join(ROOT, "results"); NET = os.path.join(RES, "network"); tmp = tempfile.mkdtemp(prefix="cy_")
for _ in range(60):
    try: p4c.cytoscape_ping(); break
    except Exception: time.sleep(5)
print(p4c.cytoscape_version_info())
gs = json.load(open(os.path.join(RES, "gene_sets.json"))); nodes = pd.read_csv(os.path.join(NET, "nodes.csv")); edges = pd.read_csv(os.path.join(NET, "edges.csv"))
edges = edges[["source", "target", "score"]]; edges["interaction"] = "STRING"
nodes = nodes[nodes["id"].isin(set(edges.source) | set(edges.target))].copy()
nodes["class"] = [CLASS.get(g, "Other") for g in nodes["id"]]; nodes["docked"] = ["yes" if g in gs["docked"] else "no" for g in nodes["id"]]
p4c.close_session(False)
net = p4c.create_network_from_data_frames(nodes[["id", "origin", "class", "docked", "degree"]], edges, title="Rotenona_CBD_THC_figado_rim_STRING", collection="insilico")
classes = list(CC.keys()); shapes = ["TRIANGLE", "ROUND_RECTANGLE", "ELLIPSE", "DIAMOND", "HEXAGON", "OCTAGON", "VEE", "PARALLELOGRAM", "RECTANGLE"]
def style(name, fills):
    p4c.create_visual_style(name, defaults={"NODE_BORDER_WIDTH": 1.5, "NODE_BORDER_PAINT": "#000000", "NODE_LABEL_FONT_SIZE": 9, "EDGE_TRANSPARENCY": 170, "EDGE_STROKE_UNSELECTED_PAINT": "#9a9a9a", "NODE_LABEL_COLOR": "#000000"})
    p4c.set_node_color_mapping("class", classes, fills, mapping_type="d", style_name=name)
    p4c.set_node_shape_mapping("class", classes, shapes, style_name=name)
    p4c.set_node_size_mapping("degree", [1, 40], [14, 44], mapping_type="c", style_name=name)
    p4c.set_node_border_width_mapping("docked", ["yes", "no"], [5, 1.2], mapping_type="d", style_name=name)
    p4c.set_node_label_mapping("id", style_name=name); p4c.set_edge_line_width_mapping("score", [0.4, 1.0], [0.8, 5], mapping_type="c", style_name=name)
for mode, fills, out in (("color", [CC[c] for c in classes], "color"), ("bw", ["#" + format(int(float(CB[c]) * 255), "02x") * 3 for c in classes], "bw")):
    style(f"ins_{mode}", fills); p4c.set_visual_style(f"ins_{mode}"); p4c.layout_network("force-directed", network=net); p4c.fit_content()
    for ext in ("png", "pdf", "svg"):
        f = os.path.join(tmp, f"cy_{mode}.{ext}"); p4c.export_image(f, type=ext.upper(), overwrite_file=True, **({"zoom": 500} if ext == "png" else {}))
        d = os.path.join(ROOT, "figures", out); os.makedirs(d, exist_ok=True); shutil.copy(f, os.path.join(d, f"FigureS2_cytoscape_network_{mode}.{ext}")); print("exportado", mode, ext)
try: p4c.get_table_columns(table="node").to_csv(os.path.join(NET, "cytoscape_node_table.csv"), index=False); p4c.get_table_columns(table="edge").to_csv(os.path.join(NET, "cytoscape_edge_table.csv"), index=False)
except Exception as e: print("tables:", e)
cys = os.path.join(tmp, "insilico.cys"); p4c.save_session(cys); shutil.copy(cys, os.path.join(NET, "rotenona_network.cys")); print("sessao salva")
