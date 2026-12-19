import fs from 'node:fs';
import path from 'node:path';
import { execFileSync } from 'node:child_process';
import { marked } from 'marked';
import katex from 'katex';

const pages = [
  {
    name: 'h1_response', source: 'reference.md', file: 'index.html',
    description: 'Python Acoustic Device Testing — H1 loudspeaker magnitude and phase API, theory, parameters and a verified SMARD example.',
    summary: 'H1 loudspeaker magnitude and phase response API reference.',
    reviewNotice: ' Its content has been reviewed by a human, but is not guaranteed to be free of errors.'
  },
  {
    name: 'sss_response', source: 'reference-sss.md', file: 'sss-response.html',
    description: 'Estimate magnitude and phase with a synchronized swept sine. Run a local Genelec 8030C impulse response example and compare the complex FRF with a known reference.',
    summary: 'Synchronized swept-sine frequency response API reference.',
    version: '0.1.6.dev0',
    sourceDownload: 'sss_response.py',
    reviewNotice: ''
  },
  {
    name: 'single_tone_thd', source: 'reference-thd.md', file: 'single-tone-thd.html',
    description: 'Python Acoustic Device Testing — single-tone loudspeaker total harmonic distortion API.',
    summary: 'Single-tone loudspeaker total harmonic distortion API reference.',
    reviewNotice: ''
  },
  {
    name: 'single_tone_thd_goertzel', source: 'reference-thd-goertzel.md', file: 'single-tone-thd-goertzel.html',
    description: 'Measure loudspeaker THD at selected harmonics using the Goertzel recurrence and plot the SMARD stepped-tone result.',
    summary: 'Goertzel single-tone THD API reference.',
    version: '0.1.4.dev0',
    sourceDownload: 'goertzel_thd.py',
    reviewNotice: ''
  },
  {
    name: 'cross_correlation_delay', source: 'reference-delay.md', file: 'cross-correlation-delay.html',
    description: 'Python Acoustic Device Testing — loopback-to-microphone delay estimation with time-domain cross-correlation.',
    summary: 'Time-domain cross-correlation delay API reference.',
    reviewNotice: ''
  },
  {
    name: 'gcc_phat_delay', source: 'reference-gcc-phat.md', file: 'gcc-phat-delay.html',
    description: 'Estimate loopback-to-microphone delay with GCC-PHAT. Derive phase weighting, check the lag sign, and run the SMARD example.',
    summary: 'GCC-PHAT delay API reference.',
    version: '0.1.5.dev0',
    sourceDownload: 'gcc_phat.py',
    reviewNotice: ''
  },
  {
    name: 'spl_leq', source: 'reference-spl.md', file: 'spl-leq.html',
    description: 'Python Acoustic Device Testing — unweighted equivalent continuous sound pressure level from mono microphone recordings, with a calibrated Yamaha MSR400 example.',
    summary: 'Unweighted equivalent continuous sound pressure level API reference.',
    reviewNotice: '',
    sourceDownload: 'spl_leq.py'
  }
];

function renderMarkdown(source) {
  const equations = [];
  let markdown = fs.readFileSync(source, 'utf8');
  if (source === 'reference-sss.md') {
    // Keep the editable Markdown links valid at the repository root.
    markdown = markdown.replaceAll('](docs/', '](').replaceAll('="docs/', '="');
    markdown = markdown.replace('<!-- sss-source -->', () =>
      ['```python', sssSource.trimEnd(), '```'].join('\n'));
    markdown = markdown.replace('pyacdete.loudspeaker.sss_response', 'pyacdete.loudspeaker.<wbr>sss_response');
  }
  markdown = markdown.replace(/\$\$([\s\S]*?)\$\$/g, (_, tex) => {
    const key = `PYACDETEMATHBLOCK${equations.length}END`;
    equations.push({ key, tex: tex.trim(), display: true });
    return `\n\n${key}\n\n`;
  });
  markdown = markdown.replace(/\$([^\n$]+)\$/g, (_, tex) => {
    const key = `PYACDETEMATHINLINE${equations.length}END`;
    equations.push({ key, tex, display: false });
    return key;
  });
  let body = marked.parse(markdown, { gfm: true });
  for (const eq of equations) {
    const rendered = katex.renderToString(eq.tex, {
      displayMode: eq.display, throwOnError: true, trust: false,
      output: 'htmlAndMathml', strict: 'error'
    });
    body = eq.display
      ? body.replace(`<p>${eq.key}</p>`, `<div class="math-block">${rendered}</div>`)
      : body.replace(eq.key, rendered);
  }
  const headings = [];
  body = body.replace(/<h([1-3])>([\s\S]*?)<\/h\1>/g, (_, level, text) => {
    const plain = text.replace(/<[^>]+>/g, '');
    const id = plain.toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '');
    headings.push({ level: Number(level), text: plain, id });
    return `<h${level} id="${id}">${text}<a class="anchor" href="#${id}" aria-label="Link to ${plain}">#</a></h${level}>`;
  });
  body = body.replace(/<table>/g, '<div class="table-scroll"><table>').replace(/<\/table>/g, '</table></div>');
  body = body.replace(/<pre>/g, '<div class="code-block"><button class="copy-code" type="button" aria-label="Copy code">Copy</button><pre>').replace(/<\/pre>/g, '</pre></div>');
  const parameters = [...body.matchAll(/<dt id="(param-[^"]+)"><code>([^<]+)<\/code>/g)]
    .map(([, id, text]) => ({ level: 3, text, id }));
  return { body, headings, parameters };
}

function buildPage(page) {
  const version = page.version ?? '0.1.3';
  const { body, headings, parameters } = renderMarkdown(page.source);
  const sections = headings.filter(h => h.level === 2);
  const toc = sections.map(h => `<li><a href="#${h.id}">${h.text}</a></li>`).join('');
  const sectionLinks = sections.map(h => `<a href="#${h.id}">${h.text}</a>`).join('');
  const home = page.file === 'index.html' ? '#main' : './';
  const navigation = pages.map(p => p === page
    ? `<a class="function-link selected" href="#main" aria-current="page">${p.name}</a><div class="side-sections">${sectionLinks}</div>`
    : `<a class="function-link" href="${p.file}">${p.name}</a>`).join('\n');
  const sourceAction = `<div class="page-actions"><a href="downloads/${page.sourceDownload ?? 'loudspeaker.py'}" download>View source</a></div>`;
  const html = `<!doctype html>
<html lang="en"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="description" content="${page.description}">
<meta name="theme-color" content="#f7f9fc">
<title>pyacdete.loudspeaker.${page.name} — pyacdete API Reference</title>
<link rel="stylesheet" href="assets/katex/katex.min.css"><link rel="stylesheet" href="assets/style.css">
<script src="assets/app.js" defer></script>
</head><body>
<a class="skip-link" href="#main">Skip to content</a>
<header class="topbar"><div class="topbar-inner">
<button class="menu-toggle" type="button" aria-label="Open navigation" aria-expanded="false">☰</button>
<a class="brand" href="${home}">pyacdete<span class="version">${version}</span></a>
<span class="library-name">Python Acoustic Device Testing</span>
<div class="search-wrap"><label class="sr-only" for="doc-search">Find in this reference</label><input id="doc-search" type="search" placeholder="Find in this reference…" autocomplete="off"><kbd>/</kbd><div id="search-results" role="list" hidden></div></div>
<span class="language" aria-label="Documentation language">EN</span>
</div></header>
<div class="layout">
<aside class="sidebar" aria-label="Main navigation">
<a class="side-home" href="${home}">API reference</a><p class="sidebar-caption">Python Acoustic Device Testing</p>
<nav><p class="nav-group">Loudspeaker</p>${navigation}</nav>
<div class="sidebar-footer"><span>pyacdete ${version}</span><span>English documentation</span></div>
</aside>
<main id="main" class="document"><div class="breadcrumbs"><a href="${home}">API reference</a><span>›</span><span>loudspeaker</span></div>${sourceAction}
${body}
<footer class="page-footer"><p>Python Acoustic Device Testing · pyacdete ${version}</p><p>${page.summary}</p><p>This website was built with assistance from ChatGPT.${page.reviewNotice} Please share feedback on <a href="https://github.com/mt23fieeie/pyacdete/issues">GitHub Issues</a>.</p></footer>
</main>
<aside class="on-this-page" aria-label="On this page"><p>On this page</p><nav><ul>${toc}</ul></nav><a class="back-top" href="#main">Back to top ↑</a></aside>
</div>
<div class="menu-scrim" hidden></div>
<script type="application/json" id="search-index">${JSON.stringify([...headings, ...parameters]).replace(/</g,'\\u003c')}</script>
</body></html>`;
  fs.writeFileSync(path.join('docs', page.file), html);
  console.log(`Built ${page.file}: ${headings.length} headings.`);
}

fs.mkdirSync('docs/assets/katex', { recursive: true });
fs.copyFileSync('node_modules/katex/dist/katex.min.css', 'docs/assets/katex/katex.min.css');
fs.cpSync('node_modules/katex/dist/fonts', 'docs/assets/katex/fonts', { recursive: true });
const sourceDir = 'python/pyacdete/pyacdete';
const splSource = fs.readFileSync(path.join(sourceDir, 'spl_leq.py'), 'utf8');
const loudspeakerSource = fs.readFileSync(path.join(sourceDir, 'loudspeaker.py'), 'utf8');
const goertzelSource = fs.readFileSync(path.join(sourceDir, 'goertzel_thd.py'), 'utf8');
const gccSource = fs.readFileSync(path.join(sourceDir, 'gcc_phat.py'), 'utf8');
const sssSource = fs.readFileSync(path.join(sourceDir, 'sss_response.py'), 'utf8');
// Inline the measurement modules so the download works outside the package.
fs.writeFileSync('docs/downloads/loudspeaker.py', loudspeakerSource
  .replace('from .sss_response import sss_response, synchronized_sweep', () => sssSource.trimEnd())
  .replace('from .gcc_phat import gcc_phat_delay', () => gccSource.trimEnd())
  .replace('from .goertzel_thd import single_tone_thd_goertzel', () => goertzelSource.trimEnd())
  .replace('from .spl_leq import spl_leq', () => splSource.trimEnd()));
fs.writeFileSync('docs/downloads/spl_leq.py', splSource);
fs.writeFileSync('docs/downloads/goertzel_thd.py', goertzelSource);
fs.writeFileSync('docs/downloads/gcc_phat.py', gccSource);
fs.writeFileSync('docs/downloads/sss_response.py', sssSource);
fs.copyFileSync('python/pyacdete/examples/sss_response/run_genelec_sss.py', 'docs/downloads/run_genelec_sss.py');
execFileSync(process.platform === 'win32' ? 'python' : 'python3', ['scripts/build_sss_example.py'], { stdio: 'inherit' });
fs.copyFileSync('python/pyacdete/examples/gcc_phat/run_smard_gcc_phat.py', 'docs/downloads/run_smard_gcc_phat.py');
fs.copyFileSync('python/pyacdete/examples/goertzel_thd/run_smard.py', 'docs/downloads/run_smard.py');
execFileSync(process.platform === 'win32' ? 'python' : 'python3', ['scripts/build_spl_example.py'], { stdio: 'inherit' });
fs.copyFileSync('python/pyacdete/examples/smard_delay_example.py', 'docs/downloads/smard_delay_example.py');
for (const page of pages) buildPage(page);
