"""Build a paragraph-level Word redline and verify both content projections.

Equations and figures are tracked with their paragraphs. Table insertions and
removals use Word's row revision markers. The clean DOCX remains the final
manuscript; renderers differ in their display of tracked equation objects.
"""
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
from copy import deepcopy
from datetime import datetime, timezone
from io import BytesIO
import argparse
import difflib
import hashlib
import json
import re
import unicodedata
import posixpath
from lxml import etree as E
from PIL import Image

W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'
M = 'http://schemas.openxmlformats.org/officeDocument/2006/math'
R = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
A = 'http://schemas.openxmlformats.org/drawingml/2006/main'
P = 'http://schemas.openxmlformats.org/package/2006/relationships'
NS = {'w': W, 'm': M, 'a': A}
HERE = Path(__file__).resolve().parent


def read(path):
    with ZipFile(path) as z:
        return {name: z.read(name) for name in z.namelist()}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normalized(s):
    return re.sub(r'[\s\u200b]+', '', unicodedata.normalize('NFKC', s))


def math_signature(node):
    if node.tag == f'{{{M}}}t':
        return node.text or ''
    return ('/' if node.tag == f'{{{M}}}den' else '') + ''.join(math_signature(c) for c in node)


def sequence(node, accept=True):
    raw = []
    def visit(n):
        if n.tag == f'{{{W}}}' + ('del' if accept else 'ins'):
            return
        if n.tag == f'{{{M}}}oMath':
            raw.append(('math', normalized(math_signature(n))))
            return
        if n.tag in (f'{{{W}}}t', f'{{{W}}}delText'):
            raw.append(n.text or '')
            return
        for c in n:
            visit(c)
        if n.tag == f'{{{W}}}p':
            raw.append(' ')
    visit(node)
    out, text = [], []
    def flush():
        if text:
            out.extend(('text', t) for t in re.findall(r'\w+|[^\w\s]', ''.join(text)))
            text.clear()
    for value in raw:
        if isinstance(value, str):
            text.append(value)
        else:
            flush()
            out.append(value)
    flush()
    return out


def pictures(files, node=None, accept=True):
    node = node if node is not None else E.fromstring(files['word/document.xml'])
    rel = {r.get('Id'): r.get('Target') for r in E.fromstring(files['word/_rels/document.xml.rels'])}
    out = []
    def visit(n):
        if n.tag == f'{{{W}}}' + ('del' if accept else 'ins'):
            return
        if n.tag == f'{{{A}}}blip':
            part = posixpath.normpath('word/' + rel[n.get(f'{{{R}}}embed')])
            im = Image.open(BytesIO(files[part])).convert('RGBA')
            out.append((im.size, hashlib.sha256(im.tobytes()).hexdigest()))
        for c in n:
            visit(c)
    visit(node)
    return out


def verify(baseline, revised, comparison):
    files = read(comparison)
    doc = E.fromstring(files['word/document.xml'])
    result = {}
    for label, path, accept in [('accept', revised, True), ('reject', baseline, False)]:
        source = read(path)
        expected = E.fromstring(source['word/document.xml'])
        actual_seq, expected_seq = sequence(doc, accept), sequence(expected)
        assert actual_seq == expected_seq, f'{label}: text/equation projection differs'
        image_projection = pictures(files, accept=accept)
        assert image_projection == pictures(source), f'{label}: figure projection differs'
        result[label] = dict(text_and_math_sequence_matches=True,
                             equations=sum(t == 'math' for t, _ in actual_seq),
                             figure_pixels_match=True, figures=len(image_projection))
    return result


def build(baseline, revised, output):
    old, new = read(baseline), read(revised)
    old_doc, doc = E.fromstring(old['word/document.xml']), E.fromstring(new['word/document.xml'])
    old_body, body = old_doc.find(f'{{{W}}}body'), doc.find(f'{{{W}}}body')
    old_blocks = [c for c in old_body if c.tag != f'{{{W}}}sectPr']
    new_blocks = [c for c in body if c.tag != f'{{{W}}}sectPr']
    def key(block, files):
        if block.tag in (f'{{{W}}}bookmarkStart', f'{{{W}}}bookmarkEnd'):
            return (block.tag, 'previous' if files is old else 'current',
                    block.get(f'{{{W}}}id'))
        return (block.tag, tuple(sequence(block)), tuple(pictures(files, block)))
    old_keys = [key(c, old) for c in old_blocks]
    new_keys = [key(c, new) for c in new_blocks]
    # Merge the old document's images and external links under new identifiers.
    rels = E.fromstring(new['word/_rels/document.xml.rels'])
    old_rels = E.fromstring(old['word/_rels/document.xml.rels'])
    rel_map = {}
    for i, rel in enumerate(old_rels):
        if not (rel.get('Type').endswith('/image') or rel.get('TargetMode') == 'External'):
            continue
        copied = deepcopy(rel)
        copied.set('Id', 'rIdPrevious' + str(i))
        rel_map[rel.get('Id')] = copied.get('Id')
        if rel.get('TargetMode') != 'External':
            part = posixpath.normpath('word/' + rel.get('Target'))
            target = 'media/previous_' + Path(part).name
            new['word/' + target] = old[part]
            copied.set('Target', target)
        rels.append(copied)
    # Preserve the previous document's styles and list numbering for deletions.
    styles = E.fromstring(new['word/styles.xml'])
    old_styles = E.fromstring(old['word/styles.xml'])
    style_map = {s.get(f'{{{W}}}styleId'): 'Previous_' + s.get(f'{{{W}}}styleId')
                 for s in old_styles.findall(f'{{{W}}}style')}
    numbering = E.fromstring(new['word/numbering.xml'])
    old_numbering = E.fromstring(old['word/numbering.xml'])
    num_map, abstract_map = {}, {}
    for kind, mapping in [('abstractNum', abstract_map), ('num', num_map)]:
        attr = f'{{{W}}}{kind}Id'
        start = max([int(n.get(attr)) for n in numbering.findall(f'{{{W}}}{kind}')] + [0]) + 1
        for i, n in enumerate(old_numbering.findall(f'{{{W}}}{kind}')):
            copied = deepcopy(n)
            mapping[n.get(attr)] = str(start + i)
            copied.set(attr, mapping[n.get(attr)])
            if kind == 'num':
                a = copied.find(f'{{{W}}}abstractNumId')
                a.set(f'{{{W}}}val', abstract_map[a.get(f'{{{W}}}val')])
            numbering.append(copied)
    def restyle(node):
        for n in node.iter():
            if n.tag in [f'{{{W}}}{t}' for t in ('pStyle', 'rStyle', 'tblStyle', 'basedOn', 'next', 'link')]:
                value = n.get(f'{{{W}}}val')
                if value in style_map:
                    n.set(f'{{{W}}}val', style_map[value])
            if n.tag == f'{{{W}}}numId' and n.get(f'{{{W}}}val') in num_map:
                n.set(f'{{{W}}}val', num_map[n.get(f'{{{W}}}val')])
    for style in old_styles.findall(f'{{{W}}}style'):
        copied = deepcopy(style)
        copied.set(f'{{{W}}}styleId', style_map[copied.get(f'{{{W}}}styleId')])
        copied.attrib.pop(f'{{{W}}}default', None)
        restyle(copied)
        styles.append(copied)
    bookmark_offset = max([int(n.get(f'{{{W}}}id')) for n in doc.findall('.//w:bookmarkStart', NS)] + [0]) + 1
    for block in old_blocks:
        # The previous criteria table used a very narrow descriptive column.
        # Keep its deleted text readable on the current document's page size.
        if block.tag == f'{{{W}}}tbl':
            text = ' '.join(block.xpath('.//w:t/text()', namespaces=NS))
            if text.startswith('Property S-score Entropy Gini Ratio Candidate'):
                widths = [2800] + [1312]*5
                props = block.find('w:tblPr', NS)
                width = props.find('w:tblW', NS)
                if width is not None:
                    width.set(f'{{{W}}}w', '9360')
                    width.set(f'{{{W}}}type', 'dxa')
                if props.find('w:tblLayout', NS) is None:
                    E.SubElement(props, f'{{{W}}}tblLayout', {f'{{{W}}}type': 'fixed'})
                grid = block.find('w:tblGrid', NS)
                for column, size in zip(grid, widths):
                    column.set(f'{{{W}}}w', str(size))
                for row in block.findall('w:tr', NS):
                    for cell, size in zip(row.findall('w:tc', NS), widths):
                        width = cell.find('w:tcPr/w:tcW', NS)
                        if width is not None:
                            width.set(f'{{{W}}}w', str(size))
                            width.set(f'{{{W}}}type', 'dxa')
        restyle(block)
        for n in block.iter():
            for attr in ('id', 'embed', 'link'):
                q = f'{{{R}}}{attr}'
                if n.get(q) in rel_map:
                    n.set(q, rel_map[n.get(q)])
            if n.tag in [f'{{{W}}}bookmarkStart', f'{{{W}}}bookmarkEnd']:
                n.set(f'{{{W}}}id', str(int(n.get(f'{{{W}}}id')) + bookmark_offset))
                if n.get(f'{{{W}}}name'):
                    n.set(f'{{{W}}}name', 'Previous_' + n.get(f'{{{W}}}name'))
            if n.tag == f'{{{W}}}hyperlink' and n.get(f'{{{W}}}anchor'):
                n.set(f'{{{W}}}anchor', 'Previous_' + n.get(f'{{{W}}}anchor'))
            if E.QName(n).localname == 'docPr' and n.get('id'):
                n.set('id', str(10000 + int(n.get('id'))))
    revision_id = 0
    def revision(kind):
        nonlocal revision_id
        revision_id += 1
        return E.Element(f'{{{W}}}{kind}', {f'{{{W}}}id': str(revision_id),
                         f'{{{W}}}author': 'Polina Vinogradova',
                         f'{{{W}}}date': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')})
    def format_runs(node, kind):
        for run in node.iter():
            if run.tag not in (f'{{{W}}}r', f'{{{M}}}r'):
                continue
            props = run.find(f'{{{W}}}rPr')
            if props is None:
                props = E.Element(f'{{{W}}}rPr')
                run.insert(1 if run.find(f'{{{M}}}rPr') is not None else 0, props)
            for tag, value in [('color', '0070C0' if kind == 'ins' else 'C00000'),
                               ('u', 'single') if kind == 'ins' else ('strike', 'true')]:
                existing = props.find(f'{{{W}}}{tag}')
                if existing is None:
                    existing = E.SubElement(props, f'{{{W}}}{tag}')
                existing.set(f'{{{W}}}val', value)
        if kind == 'del':
            for text in node.findall('.//w:t', NS):
                text.tag = f'{{{W}}}delText'
    def mark_paragraph(p, kind):
        props = p.find(f'{{{W}}}pPr')
        if props is None:
            props = E.Element(f'{{{W}}}pPr'); p.insert(0, props)
        run_props = props.find(f'{{{W}}}rPr')
        if run_props is None:
            run_props = E.SubElement(props, f'{{{W}}}rPr')
        run_props.append(revision(kind))
        def mark_children(parent):
            for child in list(parent):
                if child.tag == f'{{{W}}}hyperlink':
                    mark_children(child)
                elif child.tag in (f'{{{W}}}r', f'{{{M}}}oMath', f'{{{M}}}oMathPara'):
                    wrapper = revision(kind)
                    format_runs(child, kind)
                    parent.replace(child, wrapper); wrapper.append(child)
        mark_children(p)
    def mark(block, kind):
        block = deepcopy(block)
        if block.tag == f'{{{W}}}p':
            mark_paragraph(block, kind)
        elif block.tag == f'{{{W}}}tbl':
            for row in block.findall('w:tr', NS):
                props = row.find(f'{{{W}}}trPr')
                if props is None:
                    props = E.Element(f'{{{W}}}trPr'); row.insert(0, props)
                props.append(revision(kind))
            for p in block.findall('.//w:p', NS):
                mark_paragraph(p, kind)
        return block
    section = deepcopy(body.find(f'{{{W}}}sectPr'))
    for child in list(body):
        body.remove(child)
    for tag, i, j, k, l in difflib.SequenceMatcher(None, old_keys, new_keys, autojunk=False).get_opcodes():
        if tag == 'equal':
            body.extend(deepcopy(n) for n in new_blocks[k:l])
        else:
            body.extend(mark(n, 'del') for n in old_blocks[i:j])
            body.extend(mark(n, 'ins') for n in new_blocks[k:l])
    body.append(section)
    for name, element in [('word/document.xml', doc), ('word/_rels/document.xml.rels', rels),
                          ('word/styles.xml', styles), ('word/numbering.xml', numbering)]:
        new[name] = E.tostring(element, xml_declaration=True, encoding='UTF-8', standalone=True)
    settings = E.fromstring(new['word/settings.xml'])
    if settings.find(f'{{{W}}}trackRevisions') is None:
        E.SubElement(settings, f'{{{W}}}trackRevisions')
    new['word/settings.xml'] = E.tostring(settings, xml_declaration=True, encoding='UTF-8', standalone=True)
    with ZipFile(output, 'w', ZIP_DEFLATED) as z:
        for name, data in new.items():
            z.writestr(name, data)
    return revision_id


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', required=True, type=Path)
    parser.add_argument('--revised', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--baseline-note', required=True)
    args = parser.parse_args()
    baseline, revised, output = [p.resolve() for p in (args.baseline, args.revised, args.output)]
    count = build(baseline, revised, output)
    checks = dict(baseline=str(baseline.relative_to(HERE)), revised=str(revised.relative_to(HERE)),
                  comparison=str(output.relative_to(HERE)), baseline_note=args.baseline_note,
                  baseline_sha256=digest(baseline), revised_sha256=digest(revised),
                  comparison_sha256=digest(output), builder_sha256=digest(Path(__file__)),
                  method='OpenXML paragraph and table-row tracked revisions', revision_markers=count,
                  projection_checks=verify(baseline, revised, output),
                  rendering_limit='Tracked equation display varies by renderer; use the clean DOCX as the final manuscript.')
    (HERE/'comparison_checks.json').write_text(json.dumps(checks, indent=2)+'\n')
    print(json.dumps(checks, indent=2))


if __name__ == '__main__':
    main()
