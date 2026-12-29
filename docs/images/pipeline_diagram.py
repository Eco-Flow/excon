#!/usr/bin/env python3
"""
Draw the pipeline diagram from pipeline_diagram.toml, and check it against the code.

    pipeline_diagram.py                 write excon_pipeline.svg
    pipeline_diagram.py --pdf FILE      also write a PDF (needs rsvg-convert, Inkscape or Chrome)
    pipeline_diagram.py --check         fail if a process main.nf calls is missing from the
                                        diagram, if the diagram has one it doesn't call, if a step
                                        is drawn above one it reads .out from, or if the SVG
                                        is out of date
    pipeline_diagram.py --dag DAG.mmd   check the order against Nextflow's DAG too, which sees
                                        connections made through channels.
                                        DAG.mmd is from: nextflow run main.nf -preview
                                        -with-dag DAG.mmd <options>; repeat for more options

Standard library only (Python 3.11 or later, for tomllib).
"""
import argparse
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path
from xml.sax.saxutils import escape

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
SVG = HERE / 'excon_pipeline.svg'

# Geometry and colours of the hand-drawn excon_pipeline.5.svg
BLACK, GREY, TAG_GREY = '#000000', '#7f7f7f', '#555555'
WIDTH, MAIN_X, BYPASS_X, SIDE_X = 520, 198, 240, 291
LINE_W, R, SIDE_R = 8, 9, 7
STEP, INPUT_STEP, JOIN_STEP, SIDE_STEP = 56, 50, 30, 42
LABEL_H, TAG_H = 15, 13
BOX_X, BOX_RIGHT = SIDE_X - 35, WIDTH - 4


# ---------------------------------------------------------------- the code

def called_processes(script):
    """{process: file} for every process a workflow script calls, following subworkflows,
    and the names it includes but never calls."""
    text = re.sub(r'/\*.*?\*/', '', script.read_text(), flags=re.S)
    text = re.sub(r'(?m)(^|\s)//.*$', '', text)
    called, unused = {}, []
    for names, path in re.findall(r"include\s*\{([^}]*)\}\s*from\s*'([^']+)'", text):
        if path.startswith('plugin/'):
            continue
        target = (script.parent / path).resolve()
        if target.is_dir():
            target = target / 'main.nf'
        elif not target.exists():
            target = target.with_name(target.name + '.nf')
        for item in re.split(r'[;\n]', names):
            if not item.strip():
                continue
            name = item.split()[-1]
            if not re.search(r'(?<![\w.])%s\s*\(' % name, text):
                unused.append(name)
            elif re.search(r'(?m)^\s*workflow\s+\w+', target.read_text()):
                sub, sub_unused = called_processes(target)
                called |= sub
                unused += sub_unused
            else:
                called[name] = target
    return called, unused


def direct_edges(script, called):
    """(process, process) pairs where a call in the script is given PROCESS.out directly."""
    text = re.sub(r'(?m)(^|\s)//.*$', '', script.read_text())
    edges = set()
    for m in re.finditer(r'(?m)^\s*([A-Z][A-Z0-9_]+)\s*\(', text):
        depth, end = 1, m.end()
        while depth and end < len(text):
            depth += {'(': 1, ')': -1}.get(text[end], 0)
            end += 1
        if m[1] in called:
            edges |= {(a, m[1]) for a in re.findall(r'\b([A-Z][A-Z0-9_]+)\.out\b', text[m.end():end])
                      if a in called}
    return edges


def dag_edges(path):
    """The processes of a Nextflow Mermaid DAG, and its (process, process) pairs, looking
    through channel nodes. Nextflow merges connected operators into one node, where what
    comes in no longer says what goes out: a node that some process both feeds and reads is
    one of those, and isn't looked through."""
    text = path.read_text()
    names = {v: n.split(':')[-1] for v, n in re.findall(r'(v\d+)\(\["?([^"\]]+)"?\]\)', text)}
    after = {}
    for a, b in re.findall(r'(v\d+) -->(?:\|[^|]*\|)? (v\d+)', text):
        after.setdefault(a, set()).add(b)
    channels = {b for bs in after.values() for b in bs} - set(names)
    merged = {c for c in channels for p in after.get(c, ()) if p in names and c in after.get(p, ())}
    edges = set()
    for start in names:
        todo, seen = list(after.get(start, ())), set()
        while todo:
            v = todo.pop()
            if v in seen or v in merged:
                continue
            seen.add(v)
            if v in names:
                edges.add((names[start], names[v]))
            else:
                todo += after.get(v, ())
    return set(names.values()), edges


# ---------------------------------------------------------------- the drawing

class Drawing:
    def __init__(self):
        self.zones, self.boxes, self.lines, self.marks, self.text = [], [], [], [], []
        self.y_of = {}          # process: y of its station

    def line(self, points, colour):
        d = 'M ' + ' L '.join(f'{x:g},{y:g}' for x, y in points)
        self.lines.append((colour, f'<path class="line" stroke="{colour}" d="{d}"/>'))

    def station(self, x, y, r, colour, processes=()):
        self.marks.append(f'<circle class="station" stroke="{colour}" cx="{x:g}" cy="{y:g}" r="{r}"/>')
        for p in processes:
            self.y_of[p] = y

    def arrow(self, x, y, direction, colour):
        """An input's arrowhead, its point at x, y."""
        dx, dy = {'right': (-1, 0), 'left': (1, 0), 'down': (0, -1)}[direction]
        a = (x + 11 * dx + 6 * dy, y + 11 * dy + 6 * dx)
        b = (x + 11 * dx - 6 * dy, y + 11 * dy - 6 * dx)
        pts = ' '.join(f'{px:g},{py:g}' for px, py in ((x, y), a, b))
        self.marks.append(f'<polygon class="arrow" fill="{colour}" stroke="{colour}" points="{pts}"/>')

    def write(self, x, y, text, cls='label', anchor='start'):
        self.text.append(f'<text class="{cls}" x="{x:g}" y="{y:g}" text-anchor="{anchor}">{escape(text)}</text>')

    def label(self, x, y, item, anchor='start'):
        """A label with its tag under it, centred on y."""
        lines = item.get('label', '').split('\n')
        tag = tag_of(item)
        height = LABEL_H * len(lines) + (TAG_H if tag else 0)
        base = y - height / 2 + 12
        for i, text in enumerate(lines):
            self.write(x, base + i * LABEL_H, text, anchor=anchor)
        if tag:
            self.write(x, base + len(lines) * LABEL_H - 1, tag, 'tag', anchor)

    def rect(self, x, y, right, bottom, colour):
        """A pale box, on white so that one inside another keeps its own colour."""
        at = f'x="{x:g}" y="{y:g}" width="{right - x:g}" height="{bottom - y:g}"'
        return [f'<rect fill="white" {at}/>', f'<rect fill="{colour}" fill-opacity="0.14" {at}/>']


def tag_of(item):
    return f"[{', '.join(filter(None, (item['module'], item.get('tool'))))}]" if 'module' in item else ''


def name_modules(spec, called):
    """Give each station the name of its first process's module, as the module file has it:
    main.nf may include it under another name."""
    for s in spec['step']:
        for item in [s] + s.get('side', {}).get('stations', []):
            if item.get('processes'):
                name = item['processes'][0]
                m = name in called and re.search(r'(?m)^process\s+(\w+)', called[name].read_text())
                item['module'] = m[1] if m else name


def side_heights(side):
    """Space a side branch takes above and below the y it is attached at."""
    stations = side['stations']
    down = [0]
    for prev, st in zip(stations, stations[1:]):
        gap = 28 if st.get('end') else SIDE_STEP
        gap += 14 if st.get('or') else 0
        gap += 16 if prev.get('input') else 0
        down.append(down[-1] + gap)
    notes = 15 * len(side.get('notes', ())) + (8 if side.get('notes') else 0)
    top = 24 if 'title' in side else (32 if stations[0].get('or') else 16)
    title = 20 if 'title' in side else 0
    return down, top, title, notes


def layout(spec):
    """Give every step a y: evenly spaced, moved down where side branches would overlap."""
    steps, y, side_free = spec['step'], 25, 0
    ends, zone_top = {}, 0
    for i, s in enumerate(steps):
        if i:
            prev = steps[i - 1]
            if 'input' in s or 'input' in prev:
                y += INPUT_STEP
            elif not is_station(s) or not is_station(prev):
                y += JOIN_STEP
            else:
                y += STEP
            y += LABEL_H * max(0, s.get('label', '').count('\n'))
            if s.get('zone') != prev.get('zone'):           # clear of what is above, title too
                zone_top = max(prev['y'] + 24, side_free) + 34
                y = max(y, zone_top + 38 + 7 * s.get('label', '').count('\n'))
                side_free = max(side_free, zone_top)
        if s.get('id') in ends:                          # a loop comes back here
            y = max(y, ends[s['id']])
            side_free = max(side_free, y + 14)
        side = s.get('side')
        if side:
            down, top, title, notes = side_heights(side)
            if side['kind'] == 'branch':
                above = down[side.get('attach', 0)] + top + title
                y = max(y, side_free + above)
                side['ys'] = [y - down[side.get('attach', 0)] + d for d in down]
                side_free = side['ys'][-1] + 24 + notes + 10
            else:
                # leaves between the previous step and this one, and starts side by side
                start = max(y - 28, side_free + title + 6)
                y = max(y, start + 28)
                side['start'] = start
                side['ys'] = [start + top + 6 + d for d in down]
                bottom = side['ys'][-1] + 28 + notes
                if 'rejoin' in side:
                    ends[side['rejoin']] = bottom
                else:
                    side['end'] = bottom
                    if is_station(s):                    # the alternative, halfway down
                        y = max(y, (start + bottom) / 2)
                side_free = bottom + 14
        s['y'], s['top'], s['bottom'] = y, zone_top, max(y + 24, side_free if side else 0)
        if side and 'end' in side:
            y = max(y, side['end'] - (STEP - 34))
    by_id = {s['id']: s for s in steps if 'id' in s}
    for s in steps:
        if 'rejoin' in s.get('side', {}):
            s['side']['end'] = by_id[s['side']['rejoin']]['y']


def is_station(s):
    return bool(s.get('processes'))


def draw_side(d, s):
    side, ys = s['side'], s['side']['ys']
    x = side.get('x', SIDE_X)
    if side['kind'] == 'branch':
        at = ys[side.get('attach', 0)]
        d.line([(MAIN_X, at), (SIDE_X, at)], GREY)
        if len(ys) > 1:
            d.line([(SIDE_X, ys[0]), (SIDE_X, ys[-1])], GREY)
        top, bottom = ys[0], ys[-1]
    else:
        top, bottom = side['start'], side['end']
        d.line([(MAIN_X, top), (x, top), (x, bottom), (MAIN_X, bottom)], GREY)
    if 'title' in side:
        box_top = top - (22 if side['kind'] == 'branch' else 10)
        box_bottom = bottom + (18 if side['kind'] == 'branch' else 10)
        right = BOX_RIGHT - (8 if s.get('zone') else 0)
        d.boxes += d.rect(BOX_X, box_top, right, box_bottom, side['colour'])
        d.write(right - 2, box_top - 5, side['title'], 'title', 'end')
    for st, y in zip(side['stations'], ys):
        if st.get('end'):
            d.write(x + 14, y + 5, st['label'])
            continue
        d.station(x, y, SIDE_R, BLACK, st.get('processes', ()))
        d.label(x + 14, y, st)
        if st.get('or'):
            d.write(x + 14, y - 18, 'OR')
        if 'input' in st:
            iy = y + 25
            d.line([(x, iy), (x + 14, iy)], GREY)
            d.arrow(x + 20, iy, 'left', GREY)
            d.write(x + 38, iy + 5, st['input'])
    for i, note in enumerate(side.get('notes', ())):
        d.write(x + 14, ys[-1] + 34 + 15 * i, note, 'note')


def draw_bypass(d, bypass, top, bottom):
    d.line([(MAIN_X, top), (BYPASS_X, top), (BYPASS_X, bottom), (MAIN_X, bottom)], GREY)
    y = (top + bottom) / 2
    d.write(BYPASS_X + 14, y, bypass['label'])
    for i, note in enumerate(bypass.get('notes', ())):
        d.write(BYPASS_X + 14, y + 16 + 14 * i, note, 'note')


def draw(spec):
    layout(spec)
    d, steps = Drawing(), spec['step']
    # the main line, black until a step says otherwise
    for a, b in zip(steps, steps[1:]):
        d.line([(MAIN_X, a['y']), (MAIN_X, b['y'])], GREY if b.get('line') == 'optional' else BLACK)
    for s in steps:
        y = s['y']
        if 'side' in s:
            draw_side(d, s)
        if 'bypass' in s:
            end = next(t['y'] for t in steps if t.get('id') == s['bypass']['rejoin'])
            draw_bypass(d, s['bypass'], y - 28, end)
        if 'start' in s:
            d.arrow(MAIN_X, y, 'down', BLACK)
            d.write(MAIN_X - 18, y, s['start'], anchor='end')
        if 'input' in s:
            d.line([(34, y), (MAIN_X, y)], GREY)
            d.arrow(22, y, 'right', GREY)
            d.label(10, y + 17 + 7 * s['input'].count('\n'), {'label': s['input']})
        elif is_station(s):
            d.station(MAIN_X, y, R, GREY if s.get('optional') else BLACK, s.get('processes', ()))
            d.label(MAIN_X - 18, y, s, 'end')
    for name, zone in spec.get('zones', {}).items():
        inside = [s for s in steps if s.get('zone') == name]
        top, bottom = inside[0]['top'], max(s['bottom'] for s in inside)
        d.zones += d.rect(4, top, BOX_RIGHT, bottom, zone['colour'])
        d.write(6, top - 5, zone['title'], 'title')
    # legend
    for i, (text, colour) in enumerate((('CORE CODE', BLACK), ('OPTIONAL', GREY))):
        y = 40 + 21 * i
        d.line([(SIDE_X + 60, y), (SIDE_X + 87, y)], colour)
        d.write(SIDE_X + 98, y + 5, text)
    d.write(SIDE_X + 60, 84, '* needs eggNOG or GO files', 'note')
    d.write(SIDE_X + 60, 99, '** needs eggNOG', 'note')

    height = max(s['bottom'] for s in steps) + 8
    # grey under black, so a branch never cuts into the main line
    lines = [x for c, x in sorted(d.lines, key=lambda cx: cx[0] == BLACK)]
    svg = f'''<?xml version="1.0" encoding="UTF-8"?>
<!-- Generated by pipeline_diagram.py from pipeline_diagram.toml: edit those, not this file -->
<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{height:g}" viewBox="0 0 {WIDTH} {height:g}">
<title>excon pipeline</title>
<style>
text {{ font-family: Helvetica, Arial, sans-serif; }}
.line {{ fill: none; stroke-width: {LINE_W}; stroke-linecap: round; stroke-linejoin: round; }}
.station {{ fill: white; stroke-width: 3; }}
.arrow {{ stroke-width: 4; stroke-linejoin: round; }}
.label {{ font-size: 14px; }}
.title {{ font-size: 14px; font-weight: bold; }}
.tag {{ font-size: 10px; fill: {TAG_GREY}; }}
.note {{ font-size: 11px; }}
</style>
<rect fill="white" width="{WIDTH}" height="{height:g}"/>
''' + '\n'.join(d.zones + d.boxes + lines + d.marks + d.text) + '\n</svg>\n'
    return svg, d.y_of


# ---------------------------------------------------------------- checks

def check(spec, y_of, dags):
    problems = []
    called, unused = called_processes(REPO / 'main.nf')
    drawn = [p for s in spec['step']
             for item in [s] + s.get('side', {}).get('stations', [])
             for p in item.get('processes', ())]
    hidden = spec.get('not_shown', {})
    for p in sorted(set(called) - set(drawn) - set(hidden)):
        problems.append(f'{p} is called in the pipeline but not on the diagram: add it to a '
                        'step in pipeline_diagram.toml, or to [not_shown] with the reason')
    for p in sorted((set(drawn) | set(hidden)) - set(called)):
        problems.append(f'{p} is on the diagram but the pipeline never calls it')
    for p in sorted({p for p in drawn if drawn.count(p) > 1 or p in hidden}):
        problems.append(f'{p} is in pipeline_diagram.toml more than once')
    for s in spec['step']:
        for item in [s] + s.get('side', {}).get('stations', []):
            if item.get('processes') and not item.get('label'):
                problems.append(f"{item['processes'][0]}: its step needs a label")
            if item is s and 'input' in s and s.get('processes'):
                problems.append(f"{s['input']!r} is an input, so it can't have processes: "
                                'put them on the step it joins above')
    seen, edges = set(), direct_edges(REPO / 'main.nf', called)
    for path in dags:
        names, e = dag_edges(path)
        if not names:
            problems.append(f'no processes found in {path}')
        seen |= names
        edges |= e
    for a, b in sorted(edges):
        if a in y_of and b in y_of and y_of[a] > y_of[b]:
            problems.append(f'{b} uses the output of {a}, but is drawn above it')
    if dags:
        print(f'DAG: {len(seen)} of {len(called)} processes seen')
        if set(called) - seen:
            print('  not in any DAG given:', ', '.join(sorted(set(called) - seen)))
    for p in unused:
        print(f'note: {p} is included but never called')
    print(f'order checked for {len(edges)} connections')
    print(f'{len(called)} processes called, {len(set(drawn))} on the diagram, {len(hidden)} left off on purpose')
    return problems


def write_pdf(svg_path, pdf):
    chrome = next((c for c in ('google-chrome', 'chromium',
                               '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome')
                   if shutil.which(c)), None)
    if shutil.which('rsvg-convert'):
        cmd = ['rsvg-convert', '-f', 'pdf', '-o', str(pdf), str(svg_path)]
    elif shutil.which('inkscape'):
        cmd = ['inkscape', str(svg_path), f'--export-filename={pdf}']
    elif chrome:
        w, h = re.search(r'viewBox="0 0 (\S+) (\S+)"', svg_path.read_text()).groups()
        page = Path(tempfile.mkdtemp()) / 'page.html'
        page.write_text(f'<style>@page{{size:{w}px {h}px;margin:0}}body{{margin:0}}svg{{display:block}}</style>'
                        + svg_path.read_text().split('?>', 1)[1])
        cmd = [chrome, '--headless=new', '--no-pdf-header-footer', f'--print-to-pdf={pdf}', page.as_uri()]
    else:
        sys.exit('ERROR: --pdf needs rsvg-convert, Inkscape or Chrome')
    subprocess.run(cmd, check=True, stderr=subprocess.DEVNULL)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--check', action='store_true', help='check only; write nothing')
    ap.add_argument('--dag', action='append', type=Path, default=[], help='a Nextflow Mermaid DAG to check against')
    ap.add_argument('--pdf', type=Path, help='also write a PDF')
    args = ap.parse_args()

    spec = tomllib.loads((HERE / 'pipeline_diagram.toml').read_text())
    name_modules(spec, called_processes(REPO / 'main.nf')[0])
    svg, y_of = draw(spec)
    problems = check(spec, y_of, args.dag)
    if args.check:
        if not SVG.exists() or SVG.read_text() != svg:
            problems.append(f'{SVG.name} is out of date: run python3 docs/images/pipeline_diagram.py')
    else:
        SVG.write_text(svg)
        print(f'wrote {SVG}')
        if args.pdf:
            write_pdf(SVG, args.pdf)
            print(f'wrote {args.pdf}')
    for p in problems:
        print(f'ERROR: {p}', file=sys.stderr)
    sys.exit(bool(problems))


if __name__ == '__main__':
    main()
