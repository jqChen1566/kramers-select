"""PyMuPDF self-check for the cjq21-2 manuscript figures.

Emits a JSON report (figure_check_report.json) and a text summary
(figure_check_report.txt) next to the figure PDFs.

Checks per figure: page size, minimum text-span font size at source and at
printed size, font names and embedding, vector text extractability, raster
images (pixel size, placed size, source dpi, dpi at printed size), text-text
overlap (intersection >= 20% of the smaller bbox), text outside the page,
panel labels required by the captions, and distance of the nearest text to
the page edge.
"""

import json
import re
from pathlib import Path

import fitz

HERE = Path(__file__).resolve().parent

# (pdf name, paper, requested print width in cm, expected panel labels,
#  expected text tokens that verify caption features)
FIGURES = [
    ("TOC_cjq21_2.pdf", "main TOC", 8.25, [],
     ["Time-reversal average", "4f Kramers", "Retained in the active space",
      "NdF"]),
    ("Fig1_workflow.pdf", "main", 16.51, [],
     ["Relativistic SCF", "Kramers pairing", "KRMCSCF", "Determinant-resolved",
      "Exact 1-RDM/2-RDM", "Pair criteria", "j weights and SOC",
      "Combined score", "two-level baseline H(n/2)"]),
    ("Fig3_EuF_NdF_merged.pdf", "main", 16.51, ["(a)", "(b)", "(c)", "(d)"],
     ["exact 2-RDM", "two-level H(n/2)", "near mean-field",
      "strong mutual information", "ECP, 8 pairs", "AE, 8 pairs", "AE, 7 pairs",
      "4f⁴6s¹", "NdF relative energies"]),
    ("Fig_topk_energy.pdf", "main", 16.51, ["(a)", "(b)"],
     ["|n−1| (= s_p)", "s_pp", "I", "score", "k ≥ 7",
      "NdF, fourteen-pair pool", "N2, physical comparison"]),
    ("Fig5_interpair_N2_merged.pdf", "main", 16.51, ["(a)", "(b)", "(c)"],
     ["EuF", "NdF", "N2 ten-pair pool", "I_inter (nats)", "33 Eu:f", "1 Nd:f",
      "3σg", "3σu", "1πg"]),
    ("Fig_CeF3_closure.pdf", "main", 16.51, ["(a)", "(b)"],
     ["0.104", "0.164", "0.0585", "0.0509", "0.0349", "0.0051",
      "4f entropy partition", "Ligand metrics"]),
    ("Fig2_LaF_criteria.pdf", "SI", 16.0, ["(a)", "(b)"],
     ["exact 2-RDM", "two-level H(n/2)", "Mutual information I = ΔI",
      "LaF, CAS(8,8)"]),
    ("Fig6_drop_energy.pdf", "SI", 16.0, ["(a)", "(b)"],
     ["ρ = +0.79", "ρ = −0.79", "35,36,37", "26,35,36", "Selection score",
      "|n − 1|", "ΔE_drop (mHa)"]),
]


def analyse(pdf_path, requested_cm):
    doc = fitz.open(pdf_path)
    page = doc[0]
    width_cm = page.rect.width / 72.0 * 2.54
    height_cm = page.rect.height / 72.0 * 2.54
    scale = requested_cm / width_cm

    spans = []
    boxes = []
    fonts = set()
    for block in page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for span in line["spans"]:
                text = span["text"].strip()
                if not text:
                    continue
                spans.append({"text": text, "size": span["size"],
                              "font": span["font"],
                              "bbox": [round(v, 2) for v in span["bbox"]]})
                fonts.add(span["font"])
                boxes.append((fitz.Rect(span["bbox"]), text))

    overlaps = []
    max_overlap = 0.0
    for i in range(len(boxes)):
        ri, ti = boxes[i]
        for j in range(i + 1, len(boxes)):
            rj, tj = boxes[j]
            inter = ri & rj
            if inter.is_empty or inter.width <= 0 or inter.height <= 0:
                continue
            small = min(ri.get_area(), rj.get_area())
            if small <= 0:
                continue
            ratio = inter.get_area() / small
            max_overlap = max(max_overlap, ratio)
            if ratio >= 0.20:
                overlaps.append({"text_a": ti[:30], "text_b": tj[:30],
                                 "fraction": round(ratio, 3)})

    page_rect = page.rect
    outside = []
    margins = []
    for rect, text in boxes:
        if (rect.x0 < page_rect.x0 - 0.5 or rect.y0 < page_rect.y0 - 0.5
                or rect.x1 > page_rect.x1 + 0.5
                or rect.y1 > page_rect.y1 + 0.5):
            outside.append(text[:30])
        margins.append(min(rect.x0, rect.y0,
                           page_rect.width - rect.x1,
                           page_rect.height - rect.y1))

    raster = []
    for image in page.get_images(full=True):
        xref, pix_w, pix_h = image[0], image[2], image[3]
        bbox = page.get_image_bbox(image)
        placed_w_cm = bbox.width / 72.0 * 2.54
        placed_h_cm = bbox.height / 72.0 * 2.54
        dpi_x = pix_w / (bbox.width / 72.0)
        dpi_y = pix_h / (bbox.height / 72.0)
        raster.append({
            "pixels": [pix_w, pix_h],
            "placed_cm_in_figure": [round(placed_w_cm, 3), round(placed_h_cm, 3)],
            "placed_cm_in_manuscript": [round(placed_w_cm * scale, 3),
                                        round(placed_h_cm * scale, 3)],
            "dpi_in_figure": [round(dpi_x, 1), round(dpi_y, 1)],
            "dpi_at_printed_size": [round(dpi_x / scale, 1),
                                    round(dpi_y / scale, 1)],
        })

    embeddings = []
    for font in page.get_fonts(full=True):
        xref = font[0]
        name, ext, ftype, content = doc.extract_font(xref)
        embeddings.append({
            "font": font[3],
            "pdf_subtype": font[2],
            "ext": ext,
            "embedded_bytes": len(content) if content else 0,
        })

    doc.close()
    min_size = min(s["size"] for s in spans) if spans else 0.0
    return {
        "page_cm": [round(width_cm, 3), round(height_cm, 3)],
        "requested_print_width_cm": requested_cm,
        "print_scale": round(scale, 4),
        "text_spans": len(spans),
        "min_font_size_source_pt": round(min_size, 2),
        "min_font_size_print_pt": round(min_size * scale, 2),
        "fonts": sorted(fonts),
        "font_embeddings": embeddings,
        "raster": raster,
        "text_overlaps": overlaps,
        "max_text_overlap_fraction": round(max_overlap, 3),
        "text_outside_page": outside,
        "min_text_edge_margin_pt": round(min(margins), 2) if margins else None,
        "extracted_text": " ".join(s["text"] for s in spans),
    }


def main():
    reports = []
    lines = []
    for name, paper, requested, panels, tokens in FIGURES:
        path = HERE / name
        r = analyse(path, requested)
        text = r.pop("extracted_text")
        found_panels = [p for p in panels if p in text]
        missing_tokens = [t for t in tokens if t not in text]
        r["expected_panel_labels"] = panels
        r["panel_labels_found"] = found_panels
        r["panel_labels_ok"] = found_panels == panels
        r["required_tokens_missing"] = missing_tokens
        r["tokens_ok"] = not missing_tokens
        r["raster_dpi_at_print_ok"] = all(
            min(img["dpi_at_printed_size"]) >= 300.0 for img in r["raster"])
        r["pass"] = (
            r["min_font_size_print_pt"] >= 8.0
            and not r["text_overlaps"]
            and not r["text_outside_page"]
            and r["panel_labels_ok"]
            and r["tokens_ok"]
            and r["raster_dpi_at_print_ok"]
            and all(e["embedded_bytes"] > 0 for e in r["font_embeddings"])
        )
        r["file"] = name
        r["paper"] = paper
        reports.append(r)

        raster_txt = "none"
        if r["raster"]:
            img = r["raster"][0]
            min_print = min(min(x["dpi_at_printed_size"]) for x in r["raster"])
            min_fig = min(min(x["dpi_in_figure"]) for x in r["raster"])
            raster_txt = (f"n={len(r['raster'])}, e.g. "
                          f"{img['pixels'][0]}x{img['pixels'][1]} px; "
                          f"min {min_fig:.0f} dpi in figure, "
                          f"{min_print:.0f} dpi at print")
        lines.append(
            f"{'PASS' if r['pass'] else 'FAIL'}  {name:30s} "
            f"{r['page_cm'][0]:5.2f}x{r['page_cm'][1]:5.2f} cm  "
            f"min {r['min_font_size_source_pt']:4.2f} -> "
            f"{r['min_font_size_print_pt']:4.2f} pt  "
            f"fonts={','.join(r['fonts'])}  "
            f"overlaps={len(r['text_overlaps'])}  outside={len(r['text_outside_page'])}  "
            f"panels_ok={r['panel_labels_ok']}  tokens_ok={r['tokens_ok']}  "
            f"raster={raster_txt}"
        )

    out_json = HERE / "figure_check_report.json"
    out_txt = HERE / "figure_check_report.txt"
    out_json.write_text(json.dumps(reports, indent=2, ensure_ascii=False),
                        encoding="utf-8")
    header = ("cjq21-2 figure self-check (PyMuPDF)\n"
              "Main print width = 16.51 cm; SI print width = 16.0 cm; "
              "TOC inserted at 8.25 cm.\n")
    out_txt.write_text(header + "\n".join(lines) + "\n", encoding="utf-8")
    print(header + "\n".join(lines))
    print(f"\nwrote {out_json.name} and {out_txt.name}")


if __name__ == "__main__":
    main()
