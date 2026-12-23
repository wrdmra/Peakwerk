"""PDF, Word und XeLaTeX aus denselben Abschnitten und Bilddateien erzeugen."""
from html import escape
from pathlib import Path
import re
import tempfile
from zipfile import ZIP_DEFLATED, ZipFile

from PySide6 import QtCore as C, QtGui as G

from . import publication, ui, reporthead
from .i18n import tr


def export(folder, content, language):
    title, front, figures = content
    folder = Path(folder).absolute()
    if folder.exists():
        raise FileExistsError(f"Bitte einen neuen Ordnernamen wählen. {folder} existiert bereits.")
    if not title or not (front or figures):
        raise ValueError("Titel und mindestens einen Abschnitt oder eine Abbildung angeben.")
    front = [(f"{i}. {label}", body) for i, (label, body) in enumerate(front, 1)]
    toc = "Inhalt" if language == "Deutsch" else "Contents"
    index = [head for head, _ in front + figures]
    for text in [title, *index, *(body for _, body in front)]:
        if any(ord(c) < 32 and c not in "\n\t\r" for c in text):
            raise ValueError("Unzulässiges Steuerzeichen im Text.")
    with tempfile.TemporaryDirectory(dir=folder.parent) as tmp:
        root = Path(tmp)
        images = []
        for i, (label, plot) in enumerate(figures, 1):
            img = publication.image(plot)
            name = root / f"Fig-S{i}.png"
            if img.isNull() or not img.save(str(name), "PNG"):
                raise OSError(f"{label} konnte nicht gespeichert werden.")
            images.append((label, name, img.height()/img.width()))
        base = root / "Supporting-Information"
        headings = [("Supporting Information", title), (toc, "\n".join(index)), *front]
        _pdf(base.with_suffix(".pdf"), headings, images)
        _docx(base.with_suffix(".docx"), headings, images)
        _latex(base.with_suffix(".tex"), headings, images)
        if front:
            (root / "Experimental.txt").write_text("\n\n".join(body for _, body in front), encoding="utf-8")
        root.rename(folder)
    return folder


def _pdf(path, headings, images):
    doc = G.QTextDocument()
    doc.setDefaultStyleSheet("body {font-family: Arial; font-size: 21px; color: #172635}"
                             "h1 {font-size: 36px} h2 {font-size: 28px; color: #194b66}"
                             "p {line-height: 130%}")
    parts = ["<body>"]
    for i, (label, text) in enumerate(headings):
        tag = "h1" if i == 0 else "h2"
        br = ' style="page-break-before:always"' if i == 2 else ""
        parts.append(f"<{tag}{br}>{escape(label)}</{tag}><p>{escape(text).replace(chr(10), '<br>')}</p>")
    for label, name, ratio in images:
        doc.addResource(G.QTextDocument.ResourceType.ImageResource, C.QUrl(name.name), G.QImage(str(name)))
        width = min(1020, int(1240/ratio))
        parts.append(f'<h2 style="page-break-before:always">{escape(label)}</h2>'
                     f'<p align="center"><img src="{name.name}" width="{width}"></p>')
    doc.setHtml("".join(parts) + "</body>")
    ui.save_pdf(doc, path)


def _latex(path, headings, images):
    special = dict(zip("#$%&_{}", [chr(92)+x for x in "#$%&_{}"]))
    special.update({"\\": r"\textbackslash{}", "^": r"\textasciicircum{}", "~": r"\textasciitilde{}"})

    for symbol, value in zip("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻", "0123456789+-"):
        special[symbol] = r"\textsuperscript{" + value + "}"
    for symbol, value in zip("₀₁₂₃₄₅₆₇₈₉", "0123456789"):
        special[symbol] = r"\textsubscript{" + value + "}"

    def tex(text):
        return "".join(special.get(ch, ch) for ch in text).replace("\n", "\n\\par\n")

    lines = [r"\documentclass[11pt,a4paper]{article}", r"\usepackage{fontspec,graphicx}",
             r"\IfFontExistsTF{Arial}{\setmainfont{Arial}}{\setmainfont{Latin Modern Roman}}",
             r"\setlength{\parindent}{0pt}", r"\setlength{\parskip}{6pt}", r"\emergencystretch=3em",
             r"\begin{document}", r"\raggedright"]
    head = reporthead.active()
    header = reporthead.lines(head)
    logo, _ = reporthead.logo(head)
    foot = reporthead.footer(head, r"\thepage", r"\pageref{LastPage}")
    if header or logo or foot:
        preamble = [r"\usepackage{fancyhdr,lastpage,geometry}", r"\pagestyle{fancy}", r"\fancyhf{}"]
        parts = [tex(line) for line in header]
        if logo:
            name = "Report-Logo." + logo.extension
            (path.parent / name).write_bytes(logo.data)
            parts.insert(0, r"\includegraphics[height=25mm,width=0.9\linewidth,keepaspectratio]{" + name + "}")
        height = 16 * len(header) + (78 if logo else 0) + 10
        preamble.extend([r"\geometry{includeheadfoot,headheight=" + str(height) + "pt}",
                         r"\fancyhead[L]{\footnotesize\begin{tabular}[b]{@{}l@{}}" + r"\\".join(parts) + r"\end{tabular}}" if parts else r"\fancyhead[L]{}"])
        footer_parts = [tex(head.footer_text.strip())] if head.footer_text.strip() else []
        if head.show_page_numbers:
            footer_parts.append(tex(tr("Seite")) + r" \thepage/\pageref{LastPage}")
        preamble.append(r"\fancyfoot[C]{" + " · ".join(footer_parts) + "}")
        lines[lines.index(r"\begin{document}"):lines.index(r"\begin{document}")] = preamble
    for i, (head, body) in enumerate(headings):
        if i == 2:
            lines.append(r"\clearpage")
        lines.extend([r"\section*{" + tex(head) + "}", tex(body)])
    for head, name, _ in images:
        lines.extend([r"\clearpage", r"\section*{" + tex(head) + "}",
                      r"\includegraphics[width=\linewidth,height=0.8\textheight,keepaspectratio]{" + name.name + "}"])
    lines.append(r"\end{document}")
    path.write_text("\n".join(lines), encoding="utf-8")


def _docx(path, headings, images):
    blocks = []
    for i, (head, text) in enumerate(headings):
        blocks.append(("p", head, 36 if i == 0 else 28, i == 2))
        blocks.extend(("p", line) for line in text.splitlines())
    for label, name, ratio in images:
        width = min(5940000, int(7700000/ratio))
        blocks += [("p", label, 28, True), ("img", name, label, width, int(width*ratio))]
    write_docx(path, blocks)


def _xml(text):
    """Für XML maskiert; Zeichen, die XML nicht erlaubt, entfallen (sonst öffnet Word die Datei nicht)."""
    return escape(re.sub("[^\t\n\r\x20-\ud7ff\ue000-\ufffd\U00010000-\U0010ffff]", "", text))


def write_docx(path, blocks):
    """Minimales WordprocessingML mit eingebetteten PNGs und editierbaren Absätzen. Blöcke:
    ``("p", Text[, Größe in halben pt, neue Seite, Gliederungsebene])``, ``("img", PNG-Pfad, Beschreibung, cx, cy)``
    (EMU) und ``("table", Zeilen, Spaltenbreiten in Twips)`` mit wiederholter erster Zeile als Kopf."""
    office = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    package = "http://schemas.openxmlformats.org/package/2006"
    drawing = "http://schemas.openxmlformats.org/drawingml/2006"
    word = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
    body = [f'<w:document xmlns:w="{word}" xmlns:r="{office}" xmlns:wp="{drawing}/wordprocessingDrawing" '
            f'xmlns:a="{drawing}/main" xmlns:pic="{drawing}/picture"><w:body>']

    def paragraph(text, size=22, page=False, level=None, after=140, bold=False):
        props = "<w:keepNext/>" if level is not None else ""
        props += "<w:pageBreakBefore/>" if page else ""
        before = ' w:before="200"' if level is not None else ""
        props += f'<w:spacing{before} w:after="{after}"/>'
        props += f'<w:outlineLvl w:val="{level}"/>' if level is not None else ""
        style = "<w:b/>" if size > 22 or bold else ""
        body.append(f'<w:p><w:pPr>{props}</w:pPr><w:r><w:rPr>'
                    f'<w:rFonts w:ascii="Arial" w:hAnsi="Arial"/>{style}<w:sz w:val="{size}"/></w:rPr>'
                    f'<w:t xml:space="preserve">{_xml(text)}</w:t></w:r></w:p>')

    def table(rows, widths):
        border = "".join(f'<w:{side} w:val="single" w:sz="4" w:color="808080"/>'
                         for side in ("top", "left", "bottom", "right", "insideH", "insideV"))
        body.append(f'<w:tbl><w:tblPr><w:tblW w:w="{sum(widths)}" w:type="dxa"/><w:tblBorders>{border}</w:tblBorders>'
                    '<w:tblLayout w:type="fixed"/><w:tblCellMar><w:left w:w="80" w:type="dxa"/>'
                    '<w:right w:w="80" w:type="dxa"/></w:tblCellMar></w:tblPr><w:tblGrid>'
                    + "".join(f'<w:gridCol w:w="{w}"/>' for w in widths) + "</w:tblGrid>")
        for i, row in enumerate(rows):
            body.append("<w:tr>" + ("<w:trPr><w:tblHeader/></w:trPr>" if not i else ""))
            for text, width in zip(row, widths):
                body.append(f'<w:tc><w:tcPr><w:tcW w:w="{width}" w:type="dxa"/></w:tcPr>')
                for line in text.split("\n"):
                    paragraph(line, 17, after=0, bold=not i)
                body.append("</w:tc>")
            body.append("</w:tr>")
        body.append("</w:tbl>")
        paragraph("", after=0)  # Word verlangt einen Absatz nach der Tabelle

    rels = [f'<Relationships xmlns="{package}/relationships">']
    head = reporthead.active()
    header = reporthead.lines(head)
    logo, _ = reporthead.logo(head)
    foot = reporthead.footer(head, 1, 1)
    extra_types = ""
    references = ""
    top, bottom = 1134, 1134
    with ZipFile(path, "w", ZIP_DEFLATED) as z:
        if header or logo:
            extra_types += '<Override PartName="/word/header1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.header+xml"/>'
            references += '<w:headerReference w:type="default" r:id="rIdHeader"/>'
            rels.append(f'<Relationship Id="rIdHeader" Type="{office}/header" Target="header1.xml"/>')
            parts = [f'<w:hdr xmlns:w="{word}" xmlns:r="{office}" xmlns:wp="{drawing}/wordprocessingDrawing" xmlns:a="{drawing}/main" xmlns:pic="{drawing}/picture">']
            if logo:
                name = "Report-Logo." + logo.extension
                z.writestr("word/media/" + name, logo.data)
                if logo.extension == "jpg":
                    extra_types += '<Default Extension="jpg" ContentType="image/jpeg"/>'
                z.writestr("word/_rels/header1.xml.rels", f'<Relationships xmlns="{package}/relationships"><Relationship Id="rIdLogo" Type="{office}/image" Target="media/{name}"/></Relationships>')
                width = min(5940000, int(900000 * logo.width / logo.height))
                dims = f'cx="{width}" cy="{int(width * logo.height / logo.width)}"'
                parts.append(f'<w:p><w:r><w:drawing><wp:inline><wp:extent {dims}/><wp:docPr id="999" name="Logo"/>'
                             f'<a:graphic><a:graphicData uri="{drawing}/picture"><pic:pic><pic:nvPicPr><pic:cNvPr id="999" name="Logo"/><pic:cNvPicPr/></pic:nvPicPr>'
                             f'<pic:blipFill><a:blip r:embed="rIdLogo"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
                             f'<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext {dims}/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr>'
                             '</pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>')
            parts.extend(f'<w:p><w:r><w:t xml:space="preserve">{_xml(line)}</w:t></w:r></w:p>' for line in header)
            z.writestr("word/header1.xml", "".join(parts) + "</w:hdr>")
            top = max(top, 900 + 320 * len(header) + (1600 if logo else 0))
        if foot:
            extra_types += '<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/>'
            references += '<w:footerReference w:type="default" r:id="rIdFooter"/>'
            rels.append(f'<Relationship Id="rIdFooter" Type="{office}/footer" Target="footer1.xml"/>')
            text = escape(head.footer_text.strip())
            if head.show_page_numbers:
                text += (" · " if text else "") + escape(tr("Seite")) + " "
            body_footer = f'<w:r><w:t xml:space="preserve">{text}</w:t></w:r>'
            if head.show_page_numbers:
                body_footer += '<w:fldSimple w:instr="PAGE"/><w:r><w:t>/</w:t></w:r><w:fldSimple w:instr="NUMPAGES"/>'
            z.writestr("word/footer1.xml", f'<w:ftr xmlns:w="{word}"><w:p>{body_footer}</w:p></w:ftr>')
            bottom = 1500
        z.writestr("[Content_Types].xml", f'<Types xmlns="{package}/content-types">'
                   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                   '<Default Extension="png" ContentType="image/png"/>'
                   '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.'
                   'wordprocessingml.document.main+xml"/>' + extra_types + '</Types>')
        z.writestr("_rels/.rels", f'<Relationships xmlns="{package}/relationships">'
                   f'<Relationship Id="rId1" Type="{office}/officeDocument" Target="word/document.xml"/></Relationships>')
        pictures = {}  # Datei -> Beziehung
        drawn = 0
        for kind, *args in blocks:
            if kind == "p":
                paragraph(*args)
                continue
            if kind == "table":
                table(*args)
                continue
            name, label, cx, cy = args
            if name not in pictures:
                pictures[name] = f"rId{len(pictures) + 1}"
                z.write(name, "word/media/" + name.name)
                rels.append(f'<Relationship Id="{pictures[name]}" Type="{office}/image" Target="media/{name.name}"/>')
            drawn += 1
            dims = f'cx="{cx}" cy="{cy}"'
            body.append(f'<w:p><w:r><w:drawing><wp:inline><wp:extent {dims}/>'
                        f'<wp:docPr id="{drawn}" name="{name.name}" descr="{_xml(label)}"/>'
                        f'<a:graphic><a:graphicData uri="{drawing}/picture"><pic:pic><pic:nvPicPr>'
                        f'<pic:cNvPr id="{drawn}" name="{name.name}"/><pic:cNvPicPr/></pic:nvPicPr>'
                        f'<pic:blipFill><a:blip r:embed="{pictures[name]}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
                        f'<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext {dims}/></a:xfrm>'
                        '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic>'
                        '</a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>')
        body.append('<w:sectPr>' + references + '<w:pgSz w:w="11906" w:h="16838"/>'
                    f'<w:pgMar w:top="{top}" w:right="1134" w:bottom="{bottom}" w:left="1134" '
                    'w:header="567" w:footer="567" w:gutter="0"/></w:sectPr></w:body></w:document>')
        z.writestr("word/document.xml", "".join(body))
        z.writestr("word/_rels/document.xml.rels", "".join(rels) + "</Relationships>")
