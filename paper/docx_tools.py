"""OpenXML formatting and validation for the generated submission documents."""
from pathlib import Path
import re
from zipfile import ZipFile, ZIP_DEFLATED
import xml.etree.ElementTree as ET

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
M = "http://schemas.openxmlformats.org/officeDocument/2006/math"
NS = {"w": W, "m": M}


def read_docx(path):
    with ZipFile(path) as archive:
        return {name: archive.read(name) for name in archive.namelist()}


def write_docx(path, files):
    temporary = Path(str(path) + ".tmp")
    with ZipFile(temporary, "w", ZIP_DEFLATED) as archive:
        for name, data in files.items():
            archive.writestr(name, data)
    temporary.replace(path)


def table_layout(table, number):
    """Reserve enough room for D1-D4 labels and the grouped score headings."""
    widths = ([1850, 2500, 1450, 1850, 850, 850] if number == 1
              else [1950] + [875]*7 + [1285])
    table = re.sub(r'<w:tblGrid>.*?</w:tblGrid>',
                   '<w:tblGrid>'+''.join(f'<w:gridCol w:w="{width}"/>' for width in widths)+'</w:tblGrid>',
                   table, flags=re.S)
    if '<w:tblLayout' not in table:
        table = table.replace('<w:tblPr>', '<w:tblPr><w:tblLayout w:type="fixed"/>', 1)
    for row in re.findall(r'<w:tr(?:\s[^>]*)?>.*?</w:tr>', table, re.S):
        updated_row = row
        column = 0
        for cell in re.findall(r'<w:tc(?:\s[^>]*)?>.*?</w:tc>', row, re.S):
            match = re.search(r'<w:gridSpan w:val="(\d+)"', cell)
            span = int(match[1]) if match else 1
            width = sum(widths[column:column+span])
            updated_cell = re.sub(r'<w:tcW\b[^>]*/>', f'<w:tcW w:w="{width}" w:type="dxa"/>', cell)
            updated_row = updated_row.replace(cell, updated_cell, 1)
            column += span
        table = table.replace(row, updated_row, 1)
    return table


def readable_table(table, number):
    if number in (1, 4):
        table = table_layout(table, number)
    # Preserve the journal's head, neck and foot rules in Word as well as LaTeX.
    borders = ('<w:tblBorders><w:top w:val="single" w:sz="8" w:color="000000"/>'
               '<w:left w:val="nil"/><w:bottom w:val="single" w:sz="8" w:color="000000"/>'
               '<w:right w:val="nil"/><w:insideH w:val="nil"/><w:insideV w:val="nil"/>'
               '</w:tblBorders>')
    table = re.sub(r'<w:tblBorders>.*?</w:tblBorders>', '', table, flags=re.S)
    table = table.replace('<w:tblPr>', '<w:tblPr>'+borders, 1)
    table = re.sub(r'<w:tcPr\s*/>', '<w:tcPr></w:tcPr>', table)
    header_rows = {1: 1, 2: 1, 3: 2, 4: 3}[number]
    rows = re.findall(r'<w:tr(?:\s[^>]*)?>.*?</w:tr>', table, re.S)
    for index, row in enumerate(rows):
        updated = row
        if index < header_rows and '<w:tblHeader' not in updated:
            if '<w:trPr>' in updated:
                updated = updated.replace('<w:trPr>', '<w:trPr><w:tblHeader/>', 1)
            else:
                updated = re.sub(r'(<w:tr(?:\s[^>]*)?>)', r'\1<w:trPr><w:tblHeader/></w:trPr>', updated, count=1)
        # Explicit cell borders override the default style's rule below every
        # repeated header row. Only the last header row gets a neck rule.
        updated = re.sub(r'<w:tcBorders>.*?</w:tcBorders>', '', updated, flags=re.S)
        top = '<w:top w:val="single" w:sz="8" w:color="000000"/>' if index == 0 else '<w:top w:val="nil"/>'
        bottom = ('<w:bottom w:val="single" w:sz="8" w:color="000000"/>' if index == len(rows)-1
                  else '<w:bottom w:val="single" w:sz="6" w:color="000000"/>' if index == header_rows-1
                  else '<w:bottom w:val="nil"/>')
        updated = updated.replace('<w:tcPr>', '<w:tcPr><w:tcBorders>'+top+bottom+
                                  '<w:left w:val="nil"/><w:right w:val="nil"/></w:tcBorders>')
        table = table.replace(row, updated, 1)
    # Use a consistent readable 10 pt size in dense tables, including math.
    table = re.sub(r'<w:sz(?:Cs)? w:val="[^"]*"/>', '', table)
    table = table.replace('<w:rPr>', '<w:rPr><w:sz w:val="20"/><w:szCs w:val="20"/>')
    table = re.sub(r'<w:r>(?!<w:rPr>)', '<w:r><w:rPr><w:sz w:val="20"/><w:szCs w:val="20"/></w:rPr>', table)
    return table


def prepare_main(path):
    files = read_docx(path)
    document = files["word/document.xml"].decode()
    captions = [p for p in re.findall(r'<w:p(?:\s[^>]*)?>.*?</w:p>', document, flags=re.S)
                if 'w:val="ImageCaption"' in p]
    assert len(captions) == 3
    for caption in captions:
        document = document.replace(caption, "", 1)
    heading = ('<w:p><w:pPr><w:pStyle w:val="Heading1"/><w:pageBreakBefore/></w:pPr>'
               '<w:r><w:t>Figure legends</w:t></w:r></w:p>')
    document = document.replace(heading, "")
    # The editor requested the legends in the main manuscript. Keep each
    # complete, editable legend immediately beneath its corresponding figure.
    figures = [p for p in re.findall(r'<w:p(?:\s[^>]*)?>.*?</w:p>', document, flags=re.S)
               if '<w:drawing>' in p]
    assert len(figures) == len(captions) == 3
    for figure, caption in zip(figures, captions):
        original = figure
        if '<w:pPr>' not in figure:
            figure = figure.replace('<w:p>', '<w:p><w:pPr></w:pPr>', 1)
        figure = re.sub(r'<w:keepNext\b[^>]*/>|<w:keepLines\b[^>]*/>', '', figure)
        figure = figure.replace('<w:pPr>', '<w:pPr><w:keepNext/><w:keepLines/>', 1)
        caption = re.sub(r'<w:keepNext\b[^>]*/>|<w:keepLines\b[^>]*/>', '', caption)
        caption = caption.replace('<w:pPr>', '<w:pPr><w:keepNext w:val="0"/><w:keepLines/>', 1)
        document = document.replace(original, figure + caption, 1)
    document = re.sub(r'<w:pgMar\b[^>]*/>',
                      '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" '
                      'w:left="1440" w:header="720" w:footer="720" w:gutter="0"/>', document)
    # Pandoc's default reference has an implicit page size. Make geometry
    # explicit so Word, Pages and the journal converter use the same canvas.
    if '<w:pgSz' not in document:
        document = document.replace('<w:sectPr>', '<w:sectPr><w:pgSz w:w="12240" w:h="15840"/>', 1)
    if '<w:pgMar' not in document:
        document = document.replace('<w:sectPr>', '<w:sectPr><w:pgMar w:top="1440" w:right="1440" '
                                    'w:bottom="1440" w:left="1440" w:header="720" w:footer="720" w:gutter="0"/>', 1)
    content_types = files['[Content_Types].xml'].decode()
    if 'Extension="png"' not in content_types:
        content_types = content_types.replace('</Types>', '<Default Extension="png" ContentType="image/png"/></Types>')
    files['[Content_Types].xml'] = content_types.encode()
    # Keep the small manuscript tables together, including their captions.
    for number, table in enumerate(re.findall(r'<w:tbl>.*?</w:tbl>', document, re.S), 1):
        prepared = readable_table(table, number)
        paragraphs = re.findall(r'<w:p(?:\s[^>]*)?>.*?</w:p>', prepared, re.S)
        for index, paragraph in enumerate(paragraphs):
            flag = '<w:keepNext/>' if index < len(paragraphs)-1 else '<w:keepNext w:val="0"/>'
            if '<w:pPr>' in paragraph:
                updated = paragraph.replace('<w:pPr>', '<w:pPr>'+flag+'<w:keepLines/>', 1)
            else:
                updated = paragraph.replace('<w:p>', '<w:p><w:pPr>'+flag+'<w:keepLines/></w:pPr>', 1)
            prepared = prepared.replace(paragraph, updated, 1)
        document = document.replace(table, prepared, 1)
    for paragraph in re.findall(r'<w:p(?:\s[^>]*)?>.*?</w:p>', document, re.S):
        if 'w:val="TableCaption"' in paragraph:
            updated = paragraph.replace('<w:pPr>', '<w:pPr><w:keepNext/><w:keepLines/>', 1)
            document = document.replace(paragraph, updated, 1)
        elif ('w:val="ImageCaption"' in paragraph or 'w:val="Bibliography"' in paragraph) and '<w:keepLines' not in paragraph:
            updated = paragraph.replace('<w:pPr>', '<w:pPr><w:keepLines/>', 1)
            document = document.replace(paragraph, updated, 1)
    maximum = 5943600  # 6.5 inches in EMUs
    for drawing in re.findall(r'<w:drawing>.*?</w:drawing>', document, flags=re.S):
        extent = re.search(r'<wp:extent cx="(\d+)" cy="(\d+)"', drawing)
        if extent:
            cx, cy = int(extent[1]), int(extent[2])
            height = round(cy * maximum / cx)
            resized = re.sub(r'(<(?:wp:extent|a:ext) cx=")' + str(cx) +
                             r'(" cy=")' + str(cy) + '"',
                             rf'\g<1>{maximum}\g<2>{height}"', drawing)
            document = document.replace(drawing, resized, 1)
    files["word/document.xml"] = document.encode()
    write_docx(path, files)


def number_table(path, number):
    files = read_docx(path)
    document = files["word/document.xml"].decode()
    table = re.search(r'<w:tbl>.*?</w:tbl>', document, re.S)[0]
    document = document.replace(table, readable_table(table, number), 1)
    for paragraph in re.findall(r'<w:p(?:\s[^>]*)?>.*?</w:p>', document, flags=re.S):
        if 'w:val="TableCaption"' in paragraph:
            if re.search(r'Table \d+\.', paragraph):
                numbered = re.sub(r'Table \d+\.', f'Table {number}.', paragraph, count=1)
            else:
                numbered = re.sub(r'(<w:t\b[^>]*>)', rf'\g<1>Table {number}. ', paragraph, count=1)
            document = document.replace(paragraph, numbered, 1)
            break
    files["word/document.xml"] = document.encode()
    write_docx(path, files)


def validate_main(path):
    files = read_docx(path)
    document = ET.fromstring(files["word/document.xml"])
    paragraphs = ["".join(n.text or "" for n in p.iter()
                          if n.tag in {f"{{{W}}}t", f"{{{M}}}t"})
                  for p in document.findall(".//w:p", NS)]
    text = "\n".join(paragraphs)
    checks = dict(current_title="Analysis Choices and Ranking Stability" in text,
                  corresponding_author="Polina Vinogradova*" in text,
                  tables=len(document.findall(".//w:tbl", NS)),
                  figures=len(document.findall(".//w:drawing", NS)),
                  editable_equations=len(document.findall(".//m:oMath", NS)),
                  bibliography_entries=len(re.findall(r'^\[\d+\]', text, flags=re.M)),
                  figure_legends=[p for p in paragraphs if re.match(r'^Figure [123]\.', p)],
                  unresolved_labels=re.findall(r'\b(?:tab|fig|sec|eq):[\w:-]+|\?\?|CITATION NOT FOUND|Error! Reference', text),
                  latex_rule_residue=re.findall(r'\d-\d\(lr\)|cmidrule|toprule|bottomrule', text))
    targets = {b.get(f"{{{W}}}name") for b in document.findall(".//w:bookmarkStart", NS)}
    checks["missing_internal_targets"] = [link.get(f"{{{W}}}anchor")
        for link in document.findall(".//w:hyperlink", NS)
        if link.get(f"{{{W}}}anchor") and link.get(f"{{{W}}}anchor") not in targets]
    assert checks["current_title"] and checks["corresponding_author"]
    assert checks["tables"] == 4 and checks["figures"] == 3
    assert checks["editable_equations"] > 100 and checks["bibliography_entries"] > 15
    assert len(checks["figure_legends"]) == 3 and not checks["unresolved_labels"]
    assert not checks['latex_rule_residue']
    assert not checks["missing_internal_targets"]
    body = list(document.find('w:body', NS))
    figure_positions = [i for i, node in enumerate(body)
                        if node.find('.//w:drawing', NS) is not None]
    assert len(figure_positions) == 3
    for number, position in enumerate(figure_positions, 1):
        assert position + 1 < len(body), f'Figure {number} has no following legend'
        caption = body[position + 1]
        label = ''.join(n.text or '' for n in caption.iter()
                        if n.tag in {f'{{{W}}}t', f'{{{M}}}t'})
        assert caption.tag == f'{{{W}}}p' and label.startswith(f'Figure {number}.'), \
            f'Figure {number} legend must be directly beneath its figure in the manuscript body'
        keep_next = body[position].find('w:pPr/w:keepNext', NS)
        assert keep_next is not None and keep_next.get(f'{{{W}}}val') not in {'0', 'false', 'off'}, \
            f'Figure {number} must stay with its legend'
    assert 'Figure legends' not in paragraphs, 'Detached end-of-document legend section remains'
    checks['figure_legends_beneath_figures'] = True
    table_positions = [i for i, node in enumerate(body) if node.tag == f'{{{W}}}tbl']
    titles = []
    for number, position in enumerate(table_positions, 1):
        assert position > 0, f'Table {number} has no preceding title'
        caption = body[position - 1]
        title = ''.join(n.text or '' for n in caption.iter()
                        if n.tag in {f'{{{W}}}t', f'{{{M}}}t'})
        assert caption.tag == f'{{{W}}}p' and title.startswith(f'Table {number}.'), \
            f'Table {number} title must be directly above its table'
        titles.append(title)
    checks['table_titles'] = titles
    checks['table_titles_above_tables'] = True
    return checks
