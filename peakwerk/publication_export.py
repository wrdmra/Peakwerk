"""PDF, Word und XeLaTeX aus denselben Abschnitten und Bilddateien erzeugen."""
from html import escape
from pathlib import Path
import tempfile
from zipfile import ZIP_DEFLATED, ZipFile

from PySide6 import QtCore as C, QtGui as G

from . import publication, ui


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
    """Minimales WordprocessingML mit eingebetteten PNGs und editierbaren Absätzen."""
    office = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    package = "http://schemas.openxmlformats.org/package/2006"
    drawing = "http://schemas.openxmlformats.org/drawingml/2006"
    word = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
    body = [f'<w:document xmlns:w="{word}" xmlns:r="{office}" xmlns:wp="{drawing}/wordprocessingDrawing" '
            f'xmlns:a="{drawing}/main" xmlns:pic="{drawing}/picture"><w:body>']

    def paragraph(text, size=22, page=False):
        br = "<w:pageBreakBefore/>" if page else ""
        style = "<w:b/>" if size > 22 else ""
        body.append(f'<w:p><w:pPr>{br}<w:spacing w:after="140"/></w:pPr><w:r><w:rPr>'
                    f'<w:rFonts w:ascii="Arial" w:hAnsi="Arial"/>{style}<w:sz w:val="{size}"/></w:rPr>'
                    f'<w:t xml:space="preserve">{escape(text)}</w:t></w:r></w:p>')

    for i, (head, text) in enumerate(headings):
        paragraph(head, 36 if i == 0 else 28, i == 2)
        for line in text.splitlines():
            paragraph(line)
    rels = [f'<Relationships xmlns="{package}/relationships">']
    with ZipFile(path, "w", ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", f'<Types xmlns="{package}/content-types">'
                   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                   '<Default Extension="png" ContentType="image/png"/>'
                   '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.'
                   'wordprocessingml.document.main+xml"/></Types>')
        z.writestr("_rels/.rels", f'<Relationships xmlns="{package}/relationships">'
                   f'<Relationship Id="rId1" Type="{office}/officeDocument" Target="word/document.xml"/></Relationships>')
        for i, (label, name, ratio) in enumerate(images, 1):
            paragraph(label, 28, True)
            z.write(name, "word/media/" + name.name)
            rels.append(f'<Relationship Id="rId{i}" Type="{office}/image" Target="media/{name.name}"/>')
            width = min(5940000, int(7700000/ratio))
            dims = f'cx="{width}" cy="{int(width*ratio)}"'
            body.append(f'<w:p><w:r><w:drawing><wp:inline><wp:extent {dims}/>'
                        f'<wp:docPr id="{i}" name="{name.name}" descr="{escape(label)}"/>'
                        f'<a:graphic><a:graphicData uri="{drawing}/picture"><pic:pic><pic:nvPicPr>'
                        f'<pic:cNvPr id="{i}" name="{name.name}"/><pic:cNvPicPr/></pic:nvPicPr>'
                        f'<pic:blipFill><a:blip r:embed="rId{i}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
                        f'<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext {dims}/></a:xfrm>'
                        '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic>'
                        '</a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>')
        body.append('<w:sectPr><w:pgSz w:w="11906" w:h="16838"/>'
                    '<w:pgMar w:top="1134" w:right="1134" w:bottom="1134" w:left="1134" '
                    'w:header="567" w:footer="567" w:gutter="0"/></w:sectPr></w:body></w:document>')
        z.writestr("word/document.xml", "".join(body))
        z.writestr("word/_rels/document.xml.rels", "".join(rels) + "</Relationships>")
