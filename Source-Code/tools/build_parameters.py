"""Render PARAMETERS.md and refresh site search. Python 3.9+, standard library only.

The three ## headings have stable HTML anchors. Start a new ### section with
<!-- category | short name | optional legacy anchors --> and an explicit anchor.
Use blank lines between paragraphs, bullet lists, #### headings, TOML fences and 4-column tables.
"""
import argparse
from collections import defaultdict
from html import escape, unescape
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
DOC = HERE.parent
MATH = json.loads((HERE / "parameter_math.json").read_text(encoding="utf-8"))
MATH_TEXT = {escape(expr): markup for expr, markup in MATH.items()}
MATH_PATTERN = re.compile('|'.join(re.escape(s) for s in sorted(MATH_TEXT, key=len, reverse=True)))
TAG = re.compile(r'<a id="([a-z0-9-]+)"></a>\n')
ITEM = re.compile(r'<!-- (.+?) -->\n' + TAG.pattern + r'### (.+)')
HEADING = TAG.pattern + r'## (.+)'
TABLE = "| 参数 | 默认 | 类型、单位或可选值 | 含义与生效条件 |"


def plain(value):
    value = re.sub(r'<annotation\b.*?</annotation>', '', value, flags=re.S)
    return " ".join(unescape(re.sub(r'<[^>]*>', ' ', value)).replace("¶", "").split())


def inline(value):
    def token(m):
        code, label, link = m.groups()
        if code is not None:
            return '<code>' + escape(code) + '</code>'
        return f'<a href="{escape(link)}">{escape(label)}</a>'

    pieces = []
    end = 0
    for m in re.finditer(r'`([^`]+)`|\[([^\]]+)\]\(([#\w./-]+)\)', value):
        pieces.append(escape(value[end:m.start()]))
        pieces.append(token(m))
        end = m.end()
    pieces.append(escape(value[end:]))
    return ''.join(pieces)


def cell(value):
    # Preserve the manual's native MathML without a client-side TeX dependency.
    return MATH_PATTERN.sub(lambda m: MATH_TEXT[m[0]], inline(value))


def entry(url, title, text):
    return dict(url=url, title=title, text=text)


def section_link(key):
    return f'<a class="headerlink" aria-label="本节链接" href="#{key}">¶</a>'


def render_table(block, key, name, context, index):
    head, divider, *rows = block.splitlines()
    if head != TABLE or not rows or divider.count('---') != 4:
        raise ValueError(f'Invalid header in {key}: {head}')
    parts = [f'<div class="table-scroll" tabindex="0" role="region" aria-label="{escape(name)}参数表">',
             '<table><thead><tr>' + ''.join(f'<th scope="col">{s.strip()}</th>'
                                             for s in head[1:-1].split('|')) + '</tr></thead><tbody>']
    for row in rows:
        cells = [c.strip() for c in row[1:-1].split('|')]
        if len(cells) != 4 or not row.endswith('|'):
            raise ValueError(f'Invalid parameter row in {key}: {row}')
        label = cells[0].replace('`', '')
        anchor = key + '-' + re.sub('[^a-z0-9]+', '-', label.lower()).strip('-')
        parts.append(f'<tr id="{anchor}">' + ''.join(f'<td>{cell(s)}</td>' for s in cells) + '</tr>')
        index.append(entry('parameters.html#' + anchor, f'{label} · {name}',
                           context + ' ' + ' '.join(cells).replace('`', '')))
    return '\n'.join(parts + ['</tbody></table></div>'])


def render_item(section, part, index):
    meta, key, title = ITEM.fullmatch(section[0]).groups()
    group, short, *aliases = [v.strip() for v in meta.split('|')]
    heading = inline(title)
    scope = f'{part} {group} {short} {plain(heading)}'
    links = ''.join(f'<span id="{escape(a)}"></span>' for a in ' '.join(aliases).split())
    data = [f'<section class="param-group" id="{key}" data-scope="{escape(scope)}" aria-labelledby="{key}-title">',
            f'<h3 id="{key}-title">{links}{heading}{section_link(key)}</h3>']
    index.append(entry('parameters.html#' + key, f'{part} · {plain(heading)}',
                       group + ' ' + plain(inline(section[1]))))
    sub = ''
    for block in section[1:]:
        if block.startswith('#### '):
            if sub:
                data.append('</div>')
            sub = inline(block[5:])
            data.append(f'<div class="param-subsection"><h4>{sub}</h4>')
        elif block.startswith('- '):
            bullets = block.splitlines()
            if not all(b.startswith('- ') for b in bullets):
                raise ValueError(f'Invalid bullet list in {key}')
            data.append('<ul>' + ''.join(f'<li>{inline(b[2:])}</li>' for b in bullets) + '</ul>')
        elif block.startswith('|'):
            data.append(render_table(block, key, short, scope + ' ' + plain(sub), index))
        elif block.startswith('```toml\n') and block.endswith('\n```'):
            data.append('<pre><code>' + escape(block[8:-4]) + '</code></pre>')
        elif block.startswith(('#', '<', '```')):
            raise ValueError(f'Unexpected block in {key}: {block[:100]}')
        else:
            data.append('<p>' + inline(block) + '</p>')
    if sub:
        data.append('</div>')
    data.append('<a class="param-back" href="#param-directory">返回参数目录 ↑</a></section>')
    return group, f'<a href="#{key}">{escape(short)}</a>', '\n'.join(data)


def split_at(blocks, marker):
    starts = [i for i, b in enumerate(blocks) if re.fullmatch(marker, b)]
    if not starts:
        raise ValueError('Missing section markers')
    return blocks[:starts[0]], [blocks[i:j] for i, j in zip(starts, starts[1:] + [len(blocks)])]


def render_parameters(index):
    source = (DOC / 'PARAMETERS.md').read_text(encoding='utf-8').strip()
    blocks = re.findall(r'^```toml\n.*?\n```$|^\S.*?(?=\n\n|\Z)', source, re.S | re.M)
    preface, parts = split_at(blocks, HEADING)
    title, lead, note = preface
    directory, sections = [], []
    index.append(entry('parameters.html', title[2:], plain(inline(lead))))
    for part in parts:
        key, name = re.fullmatch(HEADING, part[0]).groups()
        summary, items = split_at(part[1:], ITEM)
        desc = '<p>' + inline(' '.join(summary)) + '</p>'
        index.append(entry('parameters.html#' + key, '输入参数 · ' + name, plain(desc)))
        sections.append(f'<section id="{key}" class="param-part" aria-labelledby="{key}-title">\n'
                        f'<h2 id="{key}-title">{name}{section_link(key)}</h2>\n{desc}')
        groups = defaultdict(list)
        for item in items:
            category, link, content = render_item(item, name, index)
            groups[category].append(link)
            sections.append(content)
        sections.append('</section>')
        directory.append(f'<div class="param-directory-row"><a href="#{key}">{name}</a><dl>')
        for category, links in groups.items():
            directory.append(f'<div><dt>{escape(category)}</dt><dd>{" ".join(links)}</dd></div>')
        directory.append('</dl></div>')
    body = '\n'.join(sections)
    if body.count('<tr id=') != len(re.findall(r'^\| `', source, re.M)):
        raise ValueError('Parameter table rows were lost during rendering')
    ids = re.findall(r' id="([^"]+)"', body)
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate section or parameter anchor')
    if set(re.findall(r'href="#([^"]+)"', body)) - set(ids) - {'param-directory'}:
        raise ValueError('Unresolved parameter link')
    return f'''
    <h1>{escape(title[2:])}</h1>
    <p>{inline(lead)}</p>
    <div id="param-directory">
      <form class="toolbar param-toolbar" role="search" hidden>
        <label for="param-search">筛选参数</label>
        <input type="search" id="param-search" placeholder="键名、模型或单位，如 dtau" autocomplete="off">
        <button type="reset">清空</button>
        <output id="param-status" for="param-search" aria-live="polite"></output>
      </form>
      <nav class="param-index" aria-label="参数目录">
        {''.join(directory)}
      </nav>
    </div>
    <p class="param-note">{inline(note)} 示例为配置片段，需与实际组分和文件对应。单位与重启方法见 <a href="io.html">IPO</a>。</p>
{body}
    '''


def manual_index():
    rows = []
    for url in ['../', './', 'transport.html', 'geometry.html', 'physics.html', 'closures.html',
                'io.html', 'changes.html', '../W7X-ReLU-lyh/', '../W7X-ReLU-TeTi/']:
        path = DOC / url
        page = (path / 'index.html' if path.is_dir() else path).read_text(encoding='utf-8')
        main = re.search(r'<main\b.*?</main>', page, re.S)[0]
        title = plain(re.search(r'<h1\b.*?</h1>', main, re.S)[0])
        if url.endswith('html') and url != 'changes.html':
            # Send readers directly to the relevant topic within a chapter.
            topics = list(re.finditer(r'<h([23]) id="([^"]+)">(.*?)</h\1>', main, re.S))
            rows.append(entry(url, title, plain(main[:topics[0].start()] if topics else main)))
            for i, topic in enumerate(topics):
                stop = topics[i+1].start() if i+1 < len(topics) else len(main)
                rows.append(entry(url + '#' + topic[2], title + ' · ' + plain(topic[3]),
                                  plain(main[topic.end():stop])))
        elif url in ('../', './'):
            rows.append(entry(url, title, plain(main)))
        else:
            rows.append(entry(url, title, plain(main.split('<section', 1)[0])))
        if url.startswith('../W7X-') or url == 'changes.html':
            for anchor, body in re.findall(r'<section\b[^>]* id="([^"]+)"[^>]*>(.*?)</section>', main, re.S):
                h = re.search(r'<h2\b.*?</h2>', body, re.S)
                if h and (url != 'changes.html' or anchor == 'revisions'):
                    rows.append(entry(url + '#' + anchor, title + ' · ' + plain(h[0]), plain(body)))
        if url == 'changes.html':
            for anchor, heading, body in re.findall(r'<li id="(change-[^"]+)"><strong>(.*?)</strong><p>(.*?)</p></li>', main, re.S):
                rows.append(entry(url + '#' + anchor, '维护改动 · ' + plain(heading), plain(body)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Fail instead of rewriting stale files.')
    args = parser.parse_args()
    index = manual_index()
    page = DOC / 'parameters.html'
    shell = page.read_text(encoding='utf-8')
    body = render_parameters(index)
    start = shell.index('>', shell.index('<main ')) + 1
    end = shell.index('</main>', start)
    result = {page: shell[:start] + body + shell[end:],
              DOC / 'search-index.js': 'window.T3D_SEARCH_INDEX = ' +
              json.dumps(index, ensure_ascii=False, separators=(',', ':')) + ';\n'}
    for path, content in result.items():
        if args.check:
            if not path.exists() or path.read_text(encoding='utf-8') != content:
                raise SystemExit(f'Out of date: {path.name}')
        else:
            path.write_text(content, encoding='utf-8')
    print(f'{body.count("<tr id=")} parameter rows, {len(index)} search entries')


if __name__ == '__main__':
    main()
