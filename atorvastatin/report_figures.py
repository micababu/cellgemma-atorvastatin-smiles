"""Rebuild the English and Polish figures directly from the saved study tables."""
from pathlib import Path
import re
import textwrap
from xml.etree import ElementTree as ET

import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent
INK, MUTED = "#172624", "#465d57"
TEAL, AMBER, GREY, GRID = "#126a60", "#d4ab71", "#c5cfcd", "#d9e1de"
ORDER = ("reference_aromatic", "kekule", "random_1", "random_2")
FORM_LABELS = {
    "en": ["A  Canonical", "B  Kekulé", "C  Traversal 1", "D  Traversal 2"],
    "pl": ["A  Kanoniczny", "B  Kekulé", "C  Kolejność 1", "D  Kolejność 2"],
}
NEW_FIGURES = ("generation_outcomes", "sampling_ratio", "baseline_agreement", "marker_panel", "generation_time")


def word(lang, en, pl):
    return pl if lang == "pl" else en


def number(x, lang, decimals=2):
    s = f"{x:.{decimals}f}".replace("-", "−")
    return s.replace(".", ",") if lang == "pl" else s


def canvas(title, lang, compact, height, bounds):
    fig = plt.figure(figsize=(4.25 if compact else 7.5, height), facecolor="white")
    fig.text(.055, .96, textwrap.fill(title, 35 if compact else 66), va="top",
             fontsize=13.7 if compact else 17.5, weight="bold", color=INK, linespacing=1.14)
    ax = fig.add_axes(bounds)
    ax.tick_params(length=0, pad=5, colors=MUTED, labelsize=9.7 if compact else 10.5)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_axisbelow(True)
    return fig, ax


def legend(fig, objects, labels, position, columns, compact):
    fig.legend(objects, labels, loc="upper left", bbox_to_anchor=position, ncol=columns,
               frameon=False, borderaxespad=0, handlelength=1.15, handletextpad=.45,
               columnspacing=1.1, labelspacing=.5, fontsize=9.3 if compact else 10.5, labelcolor=INK)


def outcomes(calls, lang, compact):
    fig, ax = canvas(word(lang, "Which spellings produced usable predictions?", "Które zapisy dały użyteczne predykcje?"),
                     lang, compact, 3.85 if compact else 3.35,
                     [.32 if compact else .24, .16, .60 if compact else .70, .52 if compact else .56])
    groups = calls.groupby("condition")
    counts = pd.DataFrame({
        "usable": groups.eligible.sum(),
        "ended_invalid": calls.assign(invalid=calls.terminal_id.isin([1, 106]) & ~calls.eligible).groupby("condition").invalid.sum(),
        "capped": calls.assign(capped=calls.reason.str.contains("token_cap")).groupby("condition").capped.sum(),
    }).loc[list(ORDER)]
    assert counts.sum(axis=1).eq(9).all()
    labels = [word(lang, "Usable", "Użyteczna"), word(lang, "Ended, failed QC", "Koniec, błąd jakości"),
              word(lang, "Hit token limit", "Limit tokenów")]
    legend(fig, [Patch(color=color) for color in (TEAL, AMBER, GREY)], labels,
           (.05, .80 if compact else .82), 2 if compact else 3, compact)
    left = np.zeros(4)
    for field, color, glyph in zip(counts, (TEAL, AMBER, GREY), ("white", INK, INK)):
        values = counts[field].to_numpy(dtype=int)
        ax.barh(range(4), values, left=left, color=color, height=.60, edgecolor="white", linewidth=.8)
        for i, n in enumerate(values):
            if n:
                ax.text(left[i]+n/2, i, str(n), ha="center", va="center", weight="bold", fontsize=11, color=glyph)
        left += values
    ax.set(yticks=range(4), yticklabels=FORM_LABELS[lang], xlim=(0, 9), xticks=[0, 3, 6, 9], ylim=(3.55, -.55))
    ax.set_xlabel(word(lang, "Primary runs per spelling", "Predykcje dla danego zapisu"), color=MUTED)
    return fig


def ratio_plot(ratios, lang, compact):
    rows = ratios[(ratios.vector == "residual") & ratios.ratio.notna()].sort_values("profile")
    assert len(rows) == 2
    fig, ax = canvas(word(lang, "How large was the SMILES effect?", "Jak duży był wpływ zapisu SMILES?"),
                     lang, compact, 3.35 if compact else 2.95,
                     [.29 if compact else .23, .23, .65 if compact else .71, .51])
    ax.set(xlim=(0, 2.26), ylim=(1.52, -.53), yticks=range(len(rows)), xticks=[0, .5, 1, 1.5, 2])
    ax.set_xticklabels([number(x, lang, 1).removesuffix(word(lang, ".0", ",0"))+"×" for x in ax.get_xticks()])
    ax.set_yticklabels([f"A549 {r.profile}\n"+FORM_LABELS[lang][ORDER.index(r.condition)].split("  ",1)[1]
                        for r in rows.itertuples()])
    ax.axvline(1, color=MUTED, lw=1.25, ls="--")
    ax.axvline(2, color="#8f642d", lw=1.25, ls=":")
    for y, row in enumerate(rows.itertuples()):
        ax.hlines(y, 0, 2.23, color=GRID, lw=1)
        ax.plot([row.ratio], [y], "o", ms=10, color=TEAL, markeredgecolor="white", zorder=3)
        ax.annotate(number(row.ratio, lang)+"×", (row.ratio, y), xytext=(8, 8), textcoords="offset points",
                    ha="left", va="bottom", weight="bold", color=TEAL, fontsize=11.5)
    fig.text(.055, .075, word(lang, "1×  Same as seed variation", "1×  Zmienność między ziarnami"), color=MUTED,
             fontsize=9.3 if compact else 10.5)
    fig.text(.055 if compact else .54, .02 if compact else .075,
             word(lang, "2×  Exploratory review threshold", "2×  Próg analizy technicznej"),
             color="#785629", fontsize=9.3 if compact else 10.5)
    return fig


def agreement(pairs, lang, compact):
    wide = pairs[pairs.vector.isin(["change", "residual"])].pivot(
        index=["profile","condition","run_a","run_b"], columns="vector", values="pearson").reset_index()
    fig, ax = canvas(word(lang, "How much agreement comes from the baseline?", "Jak poziom bazowy wpływa na zgodność?"),
                     lang, compact, 5.0 if compact else 4.35,
                     [.19 if compact else .105, .17, .74 if compact else .42, .49 if compact else .56])
    # Equal data-unit lengths on both axes make the equality line geometrically meaningful.
    ax.set_aspect("equal", adjustable="box")
    lim = (0, 1)
    ax.plot(lim, lim, color=MUTED, ls="--", lw=1.1, label=word(lang, "Equal correlation", "Równa korelacja"))
    styles = [("o", TEAL), ("^", "#91652e")]
    types = [("Canonical seed pair", "Para ziaren zapisu A"), ("Matched SMILES pair", "Para zapisów przy tym samym ziarnie")]
    for same, (marker, color), texts in zip((True, False), styles, types):
        frame = wide[(wide.condition == ORDER[0]) == same]
        ax.scatter(frame.change, frame.residual, marker=marker, s=57, color=color, alpha=.86,
                   edgecolor="white", linewidth=.7, label=word(lang, *texts))
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_ticks([0, .25, .5, .75, 1])
        axis.set_ticklabels([number(x, lang, 2).rstrip("0").rstrip(",. ") if x else "0" for x in (0,.25,.5,.75,1)])
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.grid(color=GRID, lw=.7)
    ax.set_xlabel(word(lang, "Total-change correlation", "Korelacja zmian całkowitych"), color=INK)
    ax.set_ylabel(word(lang, "Residual correlation", "Korelacja zmian resztowych"), color=INK)
    handles, labels = ax.get_legend_handles_labels()
    if compact:
        legend(fig, handles[1:], labels[1:], (.05, .81), 1, True)
    else:
        legend(fig, handles, labels, (.045, .855), 3, False)
        lower = int((wide.residual < wide.change).sum())
        fig.text(.595,.56,f"{lower} / {len(wide)}",fontsize=25,weight="bold",color=TEAL)
        explanation=word(lang,"pairs had lower correlation after baseline subtraction.",
                         "par miało niższą korelację po odjęciu poziomu bazowego.")
        fig.text(.596,.51,textwrap.fill(explanation,26),fontsize=11.2,va="top",color=MUTED,linespacing=1.35)
    return fig


def gene_panel(markers, lang, compact):
    genes = ["HMGCR","LDLR","PCSK9","HMGCS1","SREBF2","ATF4","DDIT3","HSPA5","HMOX1"]
    fig, ax = canvas(word(lang, "What did the decoder add for each gene?", "Co dekoder dodał dla każdego genu?"),
                     lang, compact, 5.45 if compact else 5.0,
                     [.21 if compact else .19, .14, .56 if compact else .60, .64 if compact else .66])
    labels = [word(lang, "Median total change", "Mediana zmiany całkowitej"),
              word(lang, "Residual range", "Zakres zmian resztowych")]
    legend(fig,[Line2D([],[],marker="D",mec=INK,mfc="white",ls="none",ms=6),
                Line2D([],[],color=TEAL,marker="o",ms=4,lw=2.2)],labels,(.05,.87 if compact else .86),
           1 if compact else 2,compact)
    ax.set(yticks=range(len(genes)), yticklabels=genes, ylim=(8.58,-.58), xlim=(-.10,.10))
    ticks=[-.1,-.05,0,.05,.1]
    ax.set_xticks(ticks, [number(x,lang,2) if x else "0" for x in ticks])
    ax.axvline(0,color=MUTED,lw=1)
    ax.axhline(4.5,color=GRID,lw=1.25)
    for y, gene in enumerate(genes):
        rows=markers[markers.gene==gene]
        low, high=rows.residual.min(), rows.residual.max()
        ax.plot([low,high],[y,y],color=TEAL,lw=2.5,solid_capstyle="round")
        ax.scatter([low,high],[y,y],s=25,color=TEAL,zorder=3)
        ax.scatter(rows.total_change.median(), y-.15, marker="D",s=27,facecolor="white",edgecolor=INK,zorder=4)
        ax.text(1.09, y, f"{rows.residual.ne(0).sum()} / {len(rows)}",transform=ax.get_yaxis_transform(),
                va="center",ha="left",fontsize=9.7,color=INK)
    ax.text(1.09, 1.025, word(lang,"Nonzero\nresidual","Reszta\n≠ 0"), transform=ax.transAxes,
            va="bottom", ha="left",fontsize=9.1,color=MUTED)
    ax.set_xlabel(word(lang,"Predicted change (normalized log1p)","Przewidywana zmiana (log1p)"),color=INK)
    return fig


def runtime(calls, lang, compact):
    minutes = calls.pivot_table(index="condition",columns="eligible",values="seconds",aggfunc="sum",
                                fill_value=0).reindex(ORDER) / 60
    fig,ax=canvas(word(lang,"Where did the GPU time go?", "Na które predykcje zużyto czas GPU?"),
                  lang,compact,3.8 if compact else 3.3,
                  [.32 if compact else .24,.17,.60 if compact else .68,.56 if compact else .58])
    ax.barh(range(4),minutes[True],height=.56,color=TEAL)
    ax.barh(range(4),minutes[False],left=minutes[True],height=.56,color=GREY)
    for y, total in enumerate(minutes.sum(axis=1)):
        ax.annotate(number(total,lang,1), (total,y),xytext=(4,0),textcoords="offset points",
                    va="center",color=INK,fontsize=9.8)
    ax.set(yticks=range(4),yticklabels=FORM_LABELS[lang],xticks=[0,30,60,90,120],xlim=(0,138),ylim=(3.5,-.5))
    ax.grid(axis="x",color=GRID,lw=.7)
    ax.set_xlabel(word(lang,"Generation time (minutes)","Czas generowania (minuty)"),color=INK)
    legend(fig,[Patch(color=TEAL),Patch(color=GREY)],
           [word(lang,"Usable runs","Użyteczne predykcje"),word(lang,"Failed runs","Odrzucone predykcje")],
           (.05,.81),2,compact)
    return fig


def save(fig, folder, name, compact):
    folder.mkdir(parents=True,exist_ok=True)
    fig.savefig(folder/(name+".svg"),facecolor="white",metadata={"Date":None})
    if not compact:
        fig.savefig(folder/(name+".png"),dpi=320,facecolor="white")
        fig.savefig(folder/(name+".pdf"),facecolor="white",metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


def build(root=ROOT):
    analysis = root/"analysis"
    calls = pd.read_csv(analysis/"coverage.csv")
    calls = calls[calls.saved & ~calls.replay]
    ratios = pd.read_csv(analysis/"ratios.csv")
    pairs = pd.read_csv(analysis/"pairs.csv")
    markers = pd.read_csv(analysis/"markers.csv")
    with matplotlib.rc_context({"font.family":"sans-serif", "font.sans-serif":["DejaVu Sans","Arial","Liberation Sans"],
                                "font.size":10.2, "text.color":INK,
                                "axes.labelpad":7, "svg.fonttype":"none", "pdf.fonttype":42,
                                "svg.hashsalt":"cellgemma-atorvastatin-figures"}):
        for lang in ("en","pl"):
            for compact in (False,True):
                folder = root/"figures"
                if compact: folder = folder/"mobile"
                if lang=="pl": folder = folder/"pl"
                for name, plot, data in zip(NEW_FIGURES,(outcomes,ratio_plot,agreement,gene_panel,runtime),
                                            (calls,ratios,pairs,markers,calls)):
                    save(plot(data,lang,compact),folder,name,compact)
    translate_originals(root)


def translate_originals(root):
    from report_polish import SVG_TEXT
    ET.register_namespace("", "http://www.w3.org/2000/svg")
    ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")
    folder=root/"figures"/"pl"
    folder.mkdir(exist_ok=True)
    for name in ("figure_1_identity","figure_2_design","coverage","distances","residual_matrix"):
        svg=ET.parse(root/"figures"/(name+".svg")).getroot()
        for el in svg.findall(".//{*}text"):
            s=el.text or ""
            if s in SVG_TEXT:
                el.text=SVG_TEXT[s]
            elif re.fullmatch(r"[−-]?\d+\.\d+",s):
                el.text=s.replace(".",",")
        xml=ET.tostring(svg,encoding="utf-8",xml_declaration=True)
        (folder/(name+".svg")).write_bytes(xml)
        with fitz.open(stream=xml,filetype="svg") as doc:
            pdf=doc.convert_to_pdf()
        with fitz.open(stream=pdf,filetype="pdf") as doc:
            page=doc[0]
            scale=2800/page.rect.width
            page.get_pixmap(matrix=fitz.Matrix(scale,scale),alpha=False).save(folder/(name+".png"))
            doc.save(folder/(name+".pdf"),no_new_id=True)


if __name__=="__main__":
    build()
