#!/usr/bin/env node

import { execSync } from "node:child_process";
import { writeFile } from "node:fs/promises";
import { assertMathNotes } from "./math_notes_browser.mjs";
import { assertIncrementalLists } from "./incremental_lists_browser.mjs";
import { assertPublishedText } from "./published_text_browser.mjs";

const baseUrl = process.argv[2] ?? "http://127.0.0.1:8080";
const debuggingUrl = process.argv[3] ?? "http://127.0.0.1:9222";
// The process of the playground's server. Each child of it evaluates the cells of one presentation.
const serverPid = process.argv[4];
const deckUrl = `${baseUrl}/presentations/specimen/`;
// The frames of the probe, of the plot and of the cell that computes R and L, and the status text of the deck.
const probeFrame = `document.querySelector('#full-canvas-live-cell iframe')`;
const plotFrame = `document.querySelector('#persistent-live-viewport iframe')`;
const cellFrame = `document.querySelector('#balanced-evidence iframe')`;
const readiness = `document.querySelector('.lcm-deck-status output').textContent`;
// A cold process loads WGLMakie before the first frame answers: about a minute, longer after a fresh install.
const coldStart = 600_000;

class DevTools {
  constructor(url) {
    this.socket = new WebSocket(url);
    this.sequence = 0;
    this.pending = new Map();
    this.events = new Map();
  }

  async connect() {
    await new Promise((resolve, reject) => {
      this.socket.addEventListener("open", resolve, { once: true });
      this.socket.addEventListener("error", reject, { once: true });
    });
    this.socket.addEventListener("message", event => {
      const message = JSON.parse(event.data);
      if (message.id) {
        const pending = this.pending.get(message.id);
        if (!pending) return;
        this.pending.delete(message.id);
        if (message.error) pending.reject(new Error(message.error.message));
        else pending.resolve(message.result);
        return;
      }
      const listeners = this.events.get(message.method) ?? [];
      listeners.splice(0).forEach(resolve => resolve(message.params));
    });
  }

  command(method, params = {}) {
    const id = ++this.sequence;
    // The socket rejects a failed command apart from its call. The error then names the line of the gate that sent it.
    const caller = new Error(method);
    const result = new Promise((resolve, reject) => this.pending.set(id, { resolve, reject: error => {
      error.stack += '\n--- called from ' + caller.stack + '\n--- params ' + JSON.stringify(params).slice(0, 300);
      reject(error);
    } }));
    this.socket.send(JSON.stringify({ id, method, params }));
    return result;
  }

  once(method) {
    return new Promise(resolve => {
      const listeners = this.events.get(method) ?? [];
      listeners.push(resolve);
      this.events.set(method, listeners);
    });
  }

  close() {
    this.socket.close();
  }
}

function assert(condition, message) {
  if (!condition) throw new Error(message);
}

async function evaluate(devtools, expression) {
  const result = await devtools.command("Runtime.evaluate", {
    expression,
    awaitPromise: true,
    returnByValue: true,
  });
  if (result.exceptionDetails) {
    throw new Error(result.exceptionDetails.exception?.description ?? result.exceptionDetails.text);
  }
  return result.result.value;
}

// A deck sets the routes of its first frames as it opens, and their pages can delay its load event while Julia starts.
// So the navigation ends with the document, and each check then waits for what it reads.
async function navigate(devtools, url) {
  const failure = new Error(`page load timed out: ${url}`);
  const loaded = devtools.once("Page.domContentEventFired");
  await devtools.command("Page.navigate", { url });
  let timer;
  try {
    await Promise.race([loaded, new Promise((_, reject) => { timer = setTimeout(reject, 15_000); })]);
  } catch (_) {
    // The address and the state of the document say whether the navigation committed and how far the document came.
    const page = await Promise.race([
      evaluate(devtools, `({ address: location.href, state: document.readyState })`),
      new Promise(resolve => setTimeout(() => resolve('no answer within 2 s'), 2_000)),
    ]).catch(error => error.message);
    failure.message += `; the page: ${JSON.stringify(page)}`;
    throw failure;
  } finally { clearTimeout(timer); }
}

async function waitUntil(devtools, expression, message, timeout = 15_000) {
  const deadline = Date.now() + timeout;
  while (Date.now() < deadline) {
    // A navigation that the condition waits for ends a look in flight with "Inspected target navigated or closed". The
    // next look reads the new page.
    const met = await evaluate(devtools, expression).catch(error => {
      if (error.message === 'Inspected target navigated or closed') return false;
      throw error;
    });
    if (met) return;
    await new Promise(resolve => setTimeout(resolve, 75));
  }
  throw new Error(message);
}

async function setViewport(devtools, width, height) {
  await devtools.command("Emulation.setDeviceMetricsOverride", {
    width,
    height,
    deviceScaleFactor: 1,
    mobile: false,
  });
  await evaluate(devtools, 'new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)))');
  await waitUntil(devtools,
    `!document.documentElement.classList.contains('lcm-viewport-settling')`,
    `viewport did not settle at ${width} × ${height}`);
}

async function inspectGeometry(devtools) {
  return evaluate(devtools, `(() => {
    const stage = document.querySelector('.reveal .slides');
    const box = stage.getBoundingClientRect();
    const liveFrames = Array.from(document.querySelectorAll('.lcm-live-viewport iframe'));
    const scaled = [];
    for (const frame of liveFrames) {
      for (let node = frame.parentElement; node && node !== document.documentElement; node = node.parentElement) {
        const transform = getComputedStyle(node).transform;
        if (!transform || transform === 'none') continue;
        const matrix = new DOMMatrix(transform);
        const scaleX = Math.hypot(matrix.a, matrix.b);
        const scaleY = Math.hypot(matrix.c, matrix.d);
        if (Math.abs(scaleX - 1) > 0.001 || Math.abs(scaleY - 1) > 0.001) {
          scaled.push({className: node.className, transform, scaleX, scaleY});
        }
      }
    }
    const overflows = Array.from(document.querySelectorAll(
      '.slides > section.present, section.present .lcm-slot, section.present .lcm-layout'
    )).map(slide => ({
      id: slide.id || slide.className,
      x: slide.scrollWidth - slide.clientWidth,
      y: slide.scrollHeight - slide.clientHeight,
    })).filter(sample => sample.x > 1 || sample.y > 1);
    // The number of the slide shown, the lowest edge of the rest of the slide, and the size of the slide's text.
    const slide = Reveal.getCurrentSlide();
    const number = slide.querySelector(':scope > .slide-number');
    const numberBox = number?.getBoundingClientRect();
    return {
      viewport: {width: innerWidth, height: innerHeight},
      stage: {left: box.left, top: box.top, width: box.width, height: box.height},
      scaled,
      overflows,
      number: number && {
        shown: number.textContent, expected: String(Reveal.getIndices().h + 1),
        top: numberBox.top, bottom: numberBox.bottom, right: numberBox.right, height: numberBox.height,
        content: Math.max(...[...slide.children].filter(node => node !== number)
          .map(node => node.getBoundingClientRect().bottom)),
        slide: {bottom: slide.getBoundingClientRect().bottom, right: slide.getBoundingClientRect().right},
        size: parseFloat(getComputedStyle(number).fontSize),
        textSize: parseFloat(getComputedStyle(slide).fontSize),
        family: getComputedStyle(number).fontFamily === getComputedStyle(slide).fontFamily,
      },
    };
  })()`);
}

async function assertGeometry(devtools, width, height) {
  await setViewport(devtools, width, height);
  const sample = await inspectGeometry(devtools);
  assert(Math.abs(sample.stage.width / sample.stage.height - 16 / 9) < 0.003,
    `stage ratio drifted at ${width} × ${height}`);
  assert(sample.stage.left >= -1 && sample.stage.top >= -1,
    `stage escaped viewport at ${width} × ${height}`);
  assert(sample.stage.left + sample.stage.width <= width + 1,
    `stage exceeds horizontal viewport at ${width} × ${height}`);
  assert(sample.stage.top + sample.stage.height <= height + 1,
    `stage exceeds vertical viewport at ${width} × ${height}`);
  assert(sample.scaled.length === 0,
    `live viewport has a scaled ancestor: ${JSON.stringify(sample.scaled)}`);
  assert(sample.overflows.length === 0,
    `slide content overflows: ${JSON.stringify(sample.overflows)}`);
  // The slide shows its number in its lower margin, below the rest of the slide, in the face of the slide and larger
  // than its text.
  const number = sample.number;
  assert(number && number.shown === number.expected && number.height > 0 &&
    number.top >= number.content - 0.5 && number.bottom <= number.slide.bottom + 0.5 &&
    number.right <= number.slide.right && number.family && number.size > number.textSize,
    `the slide does not show its number at ${width} × ${height}: ${JSON.stringify(number)}`);
  return sample;
}

async function click(devtools, selector) {
  // The click lands on the target once no animation runs on it or on an element that holds it, and nothing covers its
  // center. An animation of a pseudo-element, such as the bar of a card whose process warms up, moves no element.
  await waitUntil(devtools, `(node => {
    if (!node) return false;
    const r = node.getBoundingClientRect();
    return node.contains(document.elementFromPoint(r.x + r.width / 2, r.y + r.height / 2)) &&
      document.getAnimations().every(a => a.playState !== 'running' ||
        a.effect?.pseudoElement || !a.effect?.target?.contains(node));
  })(document.querySelector(${JSON.stringify(selector)}))`,
  'click target is still moving or covered');
  const point = await evaluate(devtools, `(() => {
    const node = document.querySelector(${JSON.stringify(selector)});
    if (!node) throw new Error('Missing click target');
    const r = node.getBoundingClientRect();
    return { x: r.x + r.width / 2, y: r.y + r.height / 2 };
  })()`);
  await devtools.command("Input.dispatchMouseEvent", {
    type: "mousePressed", ...point, button: "left", buttons: 1, clickCount: 1,
  });
  await devtools.command("Input.dispatchMouseEvent", {
    type: "mouseReleased", ...point, button: "left", buttons: 0, clickCount: 1,
  });
}

async function menuAction(devtools, handler) {
  await click(devtools, '.lcm-deck-status button[data-action="menu"]');
  await waitUntil(devtools, 'Reveal.getPlugin("menu").isOpen()', 'menu did not open');
  // The vendor menu animates for 300 ms. Wait for its actual position to settle.
  await waitUntil(devtools, `Math.abs(document.querySelector('.slide-menu.active')
    .getBoundingClientRect().left) < 1`, 'menu did not settle');
  await click(devtools, '.slide-menu-toolbar [data-panel="Custom0"]');
  await click(devtools, '[onclick="RevealMenuToolHandlers.' + handler + '(event)"]');
}

const pages = await fetch(`${debuggingUrl}/json`);
assert(pages.ok, `cannot reach Chrome DevTools at ${debuggingUrl}`);
const targets = await pages.json();
const target = targets.find(candidate => candidate.type === "page");
assert(target, "no Chrome page target is available");

const devtools = new DevTools(target.webSocketDebuggerUrl);
await devtools.connect();
await devtools.command("Page.enable");
await devtools.command("Runtime.enable");
// A crash of the page's renderer ends each pending command with "Inspected target navigated or closed". The gate says
// so when Chrome reports it.
await devtools.command("Inspector.enable");
devtools.once("Inspector.targetCrashed")
  .then(() => console.error(`the page's renderer crashed at ${new Date().toISOString()}`));
await devtools.command("Network.enable");
await devtools.command("Network.setCacheDisabled", { cacheDisabled: true });
await devtools.command("Emulation.setEmulatedMedia", { media: "" });

try {
  // The lists open the starter, whose frame would start its process. The request of its page fails meanwhile, so that
  // the process of the starter starts from its card on the landing page.
  await devtools.command("Fetch.enable", { patterns: [{ urlPattern: `${baseUrl}/presentations/starter/live/*` }] });
  let listing = true;
  const refused = (async () => {
    while (listing) {
      const paused = await Promise.race([devtools.once("Fetch.requestPaused"),
        new Promise(resolve => setTimeout(resolve, 250))]);
      if (paused) {
        await devtools.command("Fetch.failRequest", { requestId: paused.requestId, errorReason: "BlockedByClient" })
          .catch(() => { /* The page of the request has gone. */ });
      }
    }
  })();
  await assertIncrementalLists({devtools, baseUrl, evaluate, navigate, waitUntil, assert});
  listing = false;
  await refused;
  await devtools.command("Fetch.disable");
  await setViewport(devtools, 1920, 1080);
  await navigate(devtools, deckUrl);
  await waitUntil(devtools,
    `document.querySelector('.reveal.ready') && document.documentElement.dataset.lcmDeckMode === 'audience'`,
    "audience deck did not initialize");
  await evaluate(devtools, `localStorage.setItem('lcm.playground.theme', 'light')`);
  await navigate(devtools, deckUrl);
  await waitUntil(devtools, `document.documentElement.dataset.lcmDeckReady === 'true'`,
    "cached-theme deck did not initialize");
  assert(await evaluate(devtools, `document.documentElement.dataset.lcmResolvedTheme === 'light'`),
    "deck ignored the playground's cached light theme");
  await evaluate(devtools, `document.fonts.ready.then(() => new Promise(resolve =>
    requestAnimationFrame(() => requestAnimationFrame(resolve))))`);
  for (const theme of ["dark", "light"]) {
    await evaluate(devtools, `LineCableModelsTheme.select(${JSON.stringify(theme)})`);
    await assertPublishedText({ devtools, evaluate, assert }, '#title-slide h1');
    assert(await evaluate(devtools, `(() => {
      const pointer = document.querySelector('.lcm-pointer');
      return getComputedStyle(pointer, '::before').borderTopColor === 'rgb(255, 0, 0)' &&
        getComputedStyle(pointer, '::after').backgroundColor === 'rgb(255, 0, 0)';
    })()`), `presentation laser is not red in ${theme} theme`);
    assert(await evaluate(devtools, `(() => {
      const home = document.querySelector('.lcm-deck-status a[data-action="home"]');
      const menu = document.querySelector('.lcm-deck-status button[data-action="menu"]');
      return home?.getAttribute('aria-label') === 'Return to playground home' &&
        home.title === home.getAttribute('aria-label') &&
        getComputedStyle(home).color === getComputedStyle(menu).color &&
        getComputedStyle(home.querySelector('svg')).stroke === getComputedStyle(home).color &&
        getComputedStyle(home).backgroundColor === getComputedStyle(menu).backgroundColor;
    })()`), `playground home icon lost its accessible label or ${theme} styling`);
    await click(devtools, '.lcm-deck-status button[data-action="menu"]');
    await waitUntil(devtools, `Reveal.getPlugin('menu').isOpen() &&
      Math.abs(document.querySelector('.slide-menu.active').getBoundingClientRect().left) < 1`,
      'presentation tools menu did not settle');
    // The menu opens with the mark and the name of the site over its toolbar, and they lead to the landing page.
    assert(await evaluate(devtools, `(() => {
      const home = document.querySelector('.slide-menu > a.lcm-menu-home');
      return home?.nextElementSibling?.matches('.slide-menu-toolbar') && home.getAttribute('href') === '/' &&
        home.textContent === document.querySelector('meta[property="og:site_name"]').content &&
        home.querySelector('img').src === document.querySelector('link[rel="icon"]').href;
    })()`), `the menu does not open with the mark and the name of the site in ${theme}`);
    await click(devtools, '.slide-menu-toolbar [data-panel="Custom0"]');
    assert(await evaluate(devtools, `(() => {
      const tools = document.querySelector('.slide-menu-panel.active-menu-panel');
      return !tools.querySelector('a[data-action="home"], .lcm-deck-home, [onclick*="toggleScrollView"]') &&
        !tools.textContent.includes('Playground home');
    })()`), `Tools contains playground navigation or unsupported scroll mode in ${theme}`);
    await evaluate(devtools, "Reveal.getPlugin('menu').closeMenu()");
    await waitUntil(devtools, "!Reveal.getPlugin('menu').isOpen()", 'presentation menu did not close');
    // The vendor reports closed before its overlay finishes fading. Wait until
    // that overlay stops intercepting the next real text-selection gesture.
    await waitUntil(devtools, `[...document.querySelectorAll('.slide-menu, .slide-menu-overlay')]
      .every(node => node.getAnimations().every(a => a.playState !== 'running'))`,
      'presentation menu closing animation did not finish');
  }
  await click(devtools, '.lcm-deck-status a[data-action="home"]');
  await waitUntil(devtools, `location.pathname === '/' &&
    document.querySelector('.lcm-sidebar-title')?.textContent ===
      document.querySelector('meta[property="og:site_name"]')?.content`,
    'footer home icon did not navigate to the playground landing page');
  await waitUntil(devtools, `document.querySelector('article[data-presentation="specimen"][data-state] footer output')
    && document.querySelector('article[data-presentation="starter"][data-state] footer output')`,
    'the landing page does not show the state of the process of the specimen and of the starter');
  // The search keeps the presentations that hold each word, in the sidebar and in the cards, and lists the slides
  // whose titles hold one. Escape empties it.
  const searched = words => evaluate(devtools, `(async () => {
    const search = document.querySelector('.lcm-search');
    search.value = ${JSON.stringify(words)};
    search.dispatchEvent(new Event('input'));
    await new Promise(resolve => setTimeout(resolve, 500));
    const shown = selector => [...document.querySelectorAll(selector)].filter(node => !node.closest('[hidden]'));
    return {
      cards: shown('article[data-presentation]').map(card => card.dataset.presentation),
      entries: shown('#quarto-sidebar .sidebar-section a.sidebar-link').map(link => link.textContent.trim()),
      slides: shown('#quarto-sidebar .lcm-slides a').map(link => link.dataset.number + ' ' + link.textContent)
    };
  })()`);
  const found = await searched('hostile evidence');
  assert(JSON.stringify(found.cards) === '["specimen"]' &&
    found.entries.every(entry => entry === 'LCM presentation hostile specimen') &&
    JSON.stringify(found.slides) === '["1 LCM presentation hostile specimen","3 Balanced evidence"]',
    `the search for "hostile evidence" found ${JSON.stringify(found)}`);
  await evaluate(devtools, `document.querySelector('.lcm-search').dispatchEvent(
    new KeyboardEvent('keydown', { key: 'Escape' }))`);
  await waitUntil(devtools, `!document.querySelector('article[data-presentation][hidden], #quarto-sidebar [hidden]')`,
    'Escape did not empty the search');
  // Warm up, on the card of the starter, starts its process without opening the presentation. The card reads Ready
  // once the process has served the page of its cell, and the log shows that page.
  await click(devtools, 'article[data-presentation="starter"] footer button');
  await waitUntil(devtools, `location.pathname === '/' &&
    document.querySelector('article[data-presentation="starter"] footer output').textContent === 'Ready'`,
    'the starter did not warm up from its card', coldStart);
  await waitUntil(devtools, `document.querySelector('#julia-log select').value === 'starter' &&
    document.querySelector('#julia-log select').selectedOptions[0].textContent === 'starter · Ready' &&
    document.querySelector('#julia-log .lcm-dot').dataset.state === 'running' &&
    document.querySelector('#julia-log pre').textContent.includes('the page of cell 1 of 1 served')`,
    'the log of the starter does not show the page that it served');
  // The panel chooses its log in one list, which holds each presentation with cells in one row of the panel, and
  // shows the log of the presentation chosen.
  assert(await evaluate(devtools, `(() => {
    const list = document.querySelector('#julia-log select');
    const names = [...document.querySelectorAll('article[data-presentation]:has(footer:not([hidden]))')]
      .map(card => card.dataset.presentation).sort();
    return JSON.stringify([...list.options].map(option => option.value).sort()) === JSON.stringify(names) &&
      names.includes('specimen') && names.includes('starter') &&
      document.querySelector('#julia-log header').getBoundingClientRect().height <
        2 * list.getBoundingClientRect().height;
  })()`), 'the list of the Julia log does not hold each presentation with cells in one row');
  await evaluate(devtools, `(() => {
    const list = document.querySelector('#julia-log select');
    list.value = 'specimen';
    list.dispatchEvent(new Event('change'));
  })()`);
  await waitUntil(devtools, `(async () => {
    const log = (await (await fetch('presentations/specimen/log.txt', { cache: 'no-store' })).text())
      .replace(/\\x1b\\[[0-9;]*m/g, '').trimEnd();
    const shown = document.querySelector('#julia-log pre').textContent.trimEnd();
    return document.querySelector('#julia-log .lcm-dot').dataset.state ===
        document.querySelector('article[data-presentation="specimen"]').dataset.state &&
      shown === (log || 'The process of specimen has written nothing yet.');
  })()`, 'the Julia log does not show the log of the specimen once the list chooses it');
  // From its open, the deck loads the frames of its other slides, in their order, while fewer than two of them wait
  // for their page. The page of the plot loads once the card under it is ready. A script that runs before the deck's
  // own records, at each frame that the deck loads, the states of the frames and how many frames of other slides
  // wait for their page. It also records each size of the plot's canvas, from the moment WGLMakie's spinner leaves.
  const { identifier } = await devtools.command("Page.addScriptToEvaluateOnNewDocument", { source: `
    if (window.top === window) addEventListener('DOMContentLoaded', () => {
      const frames = [...document.querySelectorAll('iframe[data-lcm-src]')];
      const counted = new Set();
      window.__loads = [];
      new MutationObserver(() => frames.filter(frame => frame.hasAttribute('src') && !counted.has(frame))
        .forEach(frame => {
          counted.add(frame);
          const present = document.querySelector('.slides > section.present');
          window.__loads.push({ route: frame.dataset.lcmSrc,
            states: Object.fromEntries(frames.map(other => [other.dataset.lcmSrc, other.dataset.lcmState ?? ''])),
            waiting: frames.filter(other => !present?.contains(other) && other.hasAttribute('src') &&
              !['ready', 'unavailable'].includes(other.dataset.lcmState)).length });
        })).observe(document.body, { subtree: true, attributeFilter: ['src'] });
      window.__plotSizes = [];
      const sample = () => {
        const page = document.querySelector('#persistent-live-viewport iframe').contentDocument;
        const canvas = page?.querySelector('output canvas[data-lm-suppress-shortcuts]');
        if (canvas && !page.querySelector('.wglmakie-spinner') &&
            window.__plotSizes.at(-1) !== canvas.width + ' × ' + canvas.height) {
          window.__plotSizes.push(canvas.width + ' × ' + canvas.height);
        }
        if (!window.__plotSampled) requestAnimationFrame(sample);
      };
      requestAnimationFrame(sample);
    });` });
  await navigate(devtools, deckUrl);
  await devtools.command("Page.removeScriptToEvaluateOnNewDocument", { identifier });
  await waitUntil(devtools, `document.documentElement?.dataset.lcmDeckReady === 'true'`,
    'deck did not initialize after verifying playground navigation');

  // The open of the deck at the start of the gate started the process. Once it runs, it evaluates the cells marked
  // autorun, about a minute when cold. Each frame then loads its page while the deck shows its first slide. A slide
  // that does not show lays out while a frame of it loads, and no more once its frames have loaded.
  const openedAt = Date.now();
  await waitUntil(devtools, `Reveal.getIndices().h === 0 &&
    [...document.querySelectorAll('iframe[data-lcm-src]')].every(frame => frame.dataset.lcmState === 'ready') &&
    !document.querySelector('.lcm-live-loading') &&
    [...document.querySelectorAll('.slides > section:not(.present)')].every(slide =>
      getComputedStyle(slide).display === 'none')`,
    'the deck did not load the frames of its other slides from its first slide', coldStart);
  const ahead = { waited: (Date.now() - openedAt) / 1000, loads: await evaluate(devtools, `window.__loads`) };
  const routes = await evaluate(devtools,
    `[...document.querySelectorAll('iframe[data-lcm-src]')].map(frame => frame.dataset.lcmSrc)`);
  const plotRoute = await evaluate(devtools, `${plotFrame}.dataset.lcmSrc`);
  const cardRoute = await evaluate(devtools,
    `document.querySelectorAll('#persistent-live-viewport iframe')[1].dataset.lcmSrc`);
  assert(ahead.loads.length === routes.length && ahead.loads[0].route === routes[0] &&
    ahead.loads.every(({ waiting }) => waiting <= 2) &&
    ahead.loads.find(({ route }) => route === plotRoute)?.states[cardRoute] === 'ready',
  `the deck did not load its frames in the order of its slides, two at most waiting, the plot after its card: ` +
    JSON.stringify(ahead.loads.map(({ route, waiting }) => [route, waiting])));

  // A figure of a slide that does not show draws no more until its slide shows. WGLMakie draws a figure at each
  // animation frame, and Chrome holds the next frame of a figure that it shows until the GPU has drawn the last one, but
  // not of a figure that it does not show. Each page of another slide that holds a canvas counts its WebGL draw calls,
  // and in 1 s on the first slide they make none.
  const hiddenDraws = await evaluate(devtools, `new Promise(resolve => {
    const pages = [...document.querySelectorAll('.slides > section:not(.present) iframe[data-lcm-src]')]
      .map(frame => frame.contentWindow).filter(page => page?.document.querySelector('output canvas'));
    pages.forEach(page => {
      page.__draws = 0;
      for (const context of [page.WebGLRenderingContext, page.WebGL2RenderingContext]) {
        for (const name of ['drawArrays', 'drawElements', 'drawArraysInstanced', 'drawElementsInstanced']) {
          const draw = context?.prototype[name];
          if (draw) context.prototype[name] = function (...values) { page.__draws++; return draw.apply(this, values); };
        }
      }
    });
    setTimeout(() => resolve(pages.map(page => [page.frameElement.dataset.lcmSrc, page.__draws])), 1000);
  })`);
  assert(hiddenDraws.length >= 2 && hiddenDraws.every(([, draws]) => draws === 0),
    `a figure of a slide that does not show drew: ${JSON.stringify(hiddenDraws)}`);

  // The plot's slide, entered then, shows its frames at once: the figure has drawn at its final size, unseen, with no
  // spinner in its page, and its canvas has the box of its parent's parent, which WGLMakie fits. It drew once, at the
  // height that the card under it leaves, and its canvas keeps that size for 60 frames after the slide shows.
  const entered = slide => evaluate(devtools, `new Promise(resolve => {
    Reveal.slide(Reveal.getIndices(document.querySelector(${JSON.stringify(slide)})).h);
    requestAnimationFrame(() => {
      const frame = document.querySelector(${JSON.stringify(slide + ' iframe')});
      const page = frame.contentDocument;
      const canvas = page.querySelector('output canvas[data-lm-suppress-shortcuts]');
      const [box, place] = [canvas, canvas?.parentElement.parentElement].map(node => node?.getBoundingClientRect());
      resolve({ loading: Boolean(document.querySelector('section.present .lcm-live-loading')),
        spinner: Boolean(page.querySelector('.wglmakie-spinner')), canvas: Boolean(canvas),
        size: canvas && [canvas.width, canvas.height],
        box: box && [box.width, box.height], place: place && [place.width, place.height] });
    });
  })`);
  const plotShown = await entered('#persistent-live-viewport');
  assert(!plotShown.loading && !plotShown.spinner && plotShown.canvas && plotShown.box[0] > 0 &&
    [0, 1].every(n => Math.abs(plotShown.box[n] - plotShown.place[n]) <= 1),
  `the plot's slide did not show its figure, drawn at its size, as it entered: ${JSON.stringify(plotShown)}`);
  // The plot draws again once its slide shows.
  await evaluate(devtools, `${plotFrame}.contentWindow.__draws = 0`);
  await evaluate(devtools, `new Promise(resolve => {
    let frames = 0;
    const count = () => (++frames < 60 ? requestAnimationFrame(count) : resolve());
    requestAnimationFrame(count);
  }).then(() => { window.__plotSampled = true; })`);
  const plotDrawn = await evaluate(devtools, `window.__plotSizes`);
  assert(plotDrawn.length === 1, `the figure of the plot did not draw once: ${JSON.stringify(plotDrawn)}`);
  const plotDraws = await evaluate(devtools, `${plotFrame}.contentWindow.__draws`);
  assert(plotDraws > 0, `the plot made no draw call in the 60 frames after its slide showed: ${plotDraws}`);

  // A figure of a fixed size keeps the size it drew at: its slide, entered, shows its frame with no spinner and with
  // its canvas at the figure's 300 px.
  const fixedShown = await entered('#a-figure-of-a-fixed-size');
  assert(!fixedShown.loading && !fixedShown.spinner && Math.round(fixedShown.box?.[0] ?? 0) === 300,
    `the figure of a fixed size did not show as it drew when its slide entered: ${JSON.stringify(fixedShown)}`);
  await evaluate(devtools, `Reveal.slide(Reveal.getIndices(document.querySelector('#persistent-live-viewport')).h)`);

  // A cell is one card, in its frame and in its placeholder. At two sizes and in both themes, before the echo cell
  // runs: Lato and JuliaMono load in the deck and in the frames, no element of a frame has a serif face, the source
  // has the size of the code of its slide, the editor shows its four lines with no scrollbar, the colors are the
  // tokens of the theme, the placeholder has the box of the live card, and no frame has a border. The card shows no
  // output, and its frame has the height of the card.
  const cellDocument = `${cellFrame}.contentDocument`;
  const selectTheme = theme => evaluate(devtools, `(() => {
    const select = document.querySelector('[data-lcm-theme-selector]');
    select.value = ${JSON.stringify(theme)}; select.dispatchEvent(new Event('change'));
  })()`);
  // A face loads when text uses it, and the deck shows no code while the frame covers the placeholder. Each page asks
  // for both faces, and each must then hold a loaded face of each family.
  const faces = `Promise.all([document, ${cellDocument}].flatMap(page =>
    ['Lato', 'JuliaMono'].map(family => page.fonts.load('1em ' + family)))).then(() =>
    [document, ${cellDocument}].every(page => ['Lato', 'JuliaMono'].every(family =>
      page.fonts.check('1em ' + family) &&
      [...page.fonts].some(face => face.family.replace(/"/g, '') === family && face.status === 'loaded'))))`;
  const cardSample = `(() => {
    const style = node => node.ownerDocument.defaultView.getComputedStyle(node);
    const family = node => style(node).fontFamily.replace(/"/g, '');
    const token = (page, property, name) => {
      const probe = page.createElement('span');
      probe.style[property] = 'var(' + name + ')';
      page.body.append(probe);
      const value = style(probe)[property];
      probe.remove();
      return value;
    };
    const figure = document.querySelector('#balanced-evidence .lcm-live-viewport');
    const frame = figure.querySelector('iframe');
    const page = frame.contentDocument;
    const editor = page.querySelector('.lcm-cell .ace_editor');
    const card = page.querySelector('div.lcm-cell');
    const box = node => {
      const r = node.getBoundingClientRect();
      const origin = node.ownerDocument === document ? { left: 0, top: 0 } : frame.getBoundingClientRect();
      return { x: origin.left + r.left, y: origin.top + r.top, width: r.width, height: r.height };
    };
    figure.classList.add('lcm-live-loading');
    const placeholder = box(figure.querySelector('div.sourceCode'));
    figure.classList.remove('lcm-live-loading');
    const pages = [...document.querySelectorAll('.lcm-live-viewport iframe')]
      .map(node => node.contentDocument).filter(other => other?.querySelector('.lc-widget-shell'));
    return {
      serif: pages.flatMap(other => [...other.querySelectorAll('*')]
        .filter(node => !/(sans-serif|monospace)$/.test(family(node))).map(node => node.tagName + ' ' + family(node))),
      source: family(editor),
      label: family(${plotFrame}.contentDocument.querySelector('label')),
      sourceSize: style(editor).fontSize,
      codeSize: style(figure.querySelector('pre.lcm-cell code')).fontSize,
      lines: page.querySelectorAll('.ace_line').length,
      // The scroller of Ace holds two rows more than it shows, and Ace scrolls it by transforms. Every row shows when
      // the rows of the editor take the height the scroller shows.
      scroll: [editor.scrollHeight - editor.clientHeight, editor.env.editor.session.getScreenLength() *
        editor.env.editor.renderer.lineHeight - editor.querySelector('.ace_scroller').clientHeight],
      scrollbars: [...editor.querySelectorAll('.ace_scrollbar')]
        .filter(bar => style(bar).display !== 'none' && bar.offsetWidth * bar.offsetHeight > 0).length,
      sourceBackground: style(card).backgroundColor,
      editorBackground: style(editor).backgroundColor,
      codeBackground: token(page, 'backgroundColor', '--lc-code-bg'),
      keyword: style(page.querySelector('.ace_line .ace_keyword')).color,
      keywordToken: token(page, 'color', '--lc-code-keyword'),
      live: box(card),
      placeholder,
      output: style(card.querySelector(':scope > output')).display,
      frameHeight: frame.getBoundingClientRect().height,
      borders: [...document.querySelectorAll('.lcm-live-viewport, .lcm-live-viewport iframe')]
        .filter(node => ['Top', 'Right', 'Bottom', 'Left'].some(side => style(node)['border' + side + 'Width'] !== '0px'))
        .length
    };
  })()`;
  await evaluate(devtools, `Reveal.slide(Reveal.getIndices(document.querySelector('#balanced-evidence')).h)`);
  await waitUntil(devtools, `${cellDocument}?.querySelectorAll('.lcm-cell .ace_line').length === 4 &&
    ${plotFrame}.contentDocument?.querySelector('label')`,
    'the editor of the echo cell or the plot did not show', coldStart);
  const cards = [];
  for (const [width, height] of [[1280, 720], [1920, 1080]]) {
    await setViewport(devtools, width, height);
    for (const theme of ['dark', 'light']) {
      await selectTheme(theme);
      await waitUntil(devtools, `${cellDocument}.documentElement.dataset.lcmResolvedTheme === '${theme}'`,
        `the frame of the echo cell did not take the ${theme} theme`);
      await waitUntil(devtools, faces, `Lato or JuliaMono did not load in the deck or in the frame of the echo cell`);
      // Ace draws again at its next frame after a change of size. The assertions below say what did not settle.
      await waitUntil(devtools, `(() => { const s = ${cardSample};
        return s.sourceSize === s.codeSize && s.scroll.every(rest => rest === 0) &&
          Math.abs(s.live.height - s.placeholder.height) <= 1 && Math.abs(s.frameHeight - s.live.height) <= 2;
      })()`, '', 5_000).catch(() => {});
      const sample = await evaluate(devtools, cardSample);
      const at = `at ${width} × ${height} in the ${theme} theme`;
      assert(sample.serif.length === 0, `elements of a cell's page have a serif face ${at}: ${sample.serif}`);
      assert(sample.source.startsWith('JuliaMono') && sample.label.startsWith('Lato'),
        `the source computes to ${sample.source} and the plot's label to ${sample.label} ${at}`);
      assert(sample.sourceSize === sample.codeSize,
        `the source has ${sample.sourceSize} and the code of its slide ${sample.codeSize} ${at}`);
      assert(sample.lines === 4 && sample.scroll.every(rest => rest === 0) && sample.scrollbars === 0,
        `the editor does not show its four lines without a scrollbar ${at}: ${JSON.stringify(sample)}`);
      assert(sample.sourceBackground === sample.codeBackground && sample.editorBackground === 'rgba(0, 0, 0, 0)' &&
        sample.keyword === sample.keywordToken, `the source does not take the tokens of the theme ${at}: ${
          JSON.stringify(sample)}`);
      assert(['x', 'y', 'width', 'height'].every(side =>
        Math.abs(sample.live[side] - sample.placeholder[side]) <= 1),
      `the placeholder ${JSON.stringify(sample.placeholder)} and the live card ${JSON.stringify(sample.live)} ` +
        `differ ${at}`);
      assert(sample.borders === 0, `${sample.borders} frames have a border ${at}`);
      assert(sample.output === 'none', `the echo cell shows an output block before its first run ${at}`);
      assert(Math.abs(sample.frameHeight - sample.live.height) <= 2,
        `the frame of the echo cell is ${sample.frameHeight} px high and its card ${sample.live.height} px ${at}`);
      cards.push({ viewport: `${width} × ${height}`, theme, size: sample.sourceSize, box: sample.live,
        frame: sample.frameHeight, source: sample.sourceBackground, keyword: sample.keyword });
    }
  }
  assert(cards[0].source !== cards[1].source && cards[0].keyword !== cards[1].keyword,
    `the colors of the source do not change with the theme selector: ${JSON.stringify(cards)}`);

  // Shift+Enter in the editor runs the cell and leaves its source as it was. The output takes the console's token in
  // both themes, in JuliaMono.
  const editorText = `${cellDocument}.querySelector('.ace_editor').env.editor.getValue()`;
  const sourceBefore = await evaluate(devtools, editorText);
  const ranR = `/\\(R = 0\\.05/.test(${cellDocument}.querySelector('div.lcm-cell > output').innerText)`;
  for (const deadline = Date.now() + 60_000; ;) {
    await evaluate(devtools, `${cellDocument}.querySelector('.ace_text-input').focus()`);
    for (const type of ['keyDown', 'keyUp']) {
      await devtools.command("Input.dispatchKeyEvent", { type, modifiers: 8, key: "Enter", code: "Enter",
        windowsVirtualKeyCode: 13, ...(type === 'keyDown' ? { text: '\r' } : {}) });
    }
    // The page takes no key before its session connects. The gate presses Shift+Enter every 5 s until R shows.
    try { await waitUntil(devtools, ranR, '', 5_000); break; } catch (_) {
      assert(Date.now() < deadline, 'Shift+Enter in the editor did not run the cell');
    }
  }
  assert(await evaluate(devtools, editorText) === sourceBefore,
    `Shift+Enter changed the source of the cell to ${JSON.stringify(await evaluate(devtools, editorText))}`);
  const consoles = [];
  for (const theme of ['dark', 'light']) {
    await selectTheme(theme);
    await waitUntil(devtools, `${cellDocument}.documentElement.dataset.lcmResolvedTheme === '${theme}'`,
      `the frame of the echo cell did not take the ${theme} theme`);
    consoles.push(await evaluate(devtools, `(() => {
      const page = ${cellDocument};
      const style = node => page.defaultView.getComputedStyle(node);
      const output = page.querySelector('div.lcm-cell > output');
      const probe = page.createElement('span');
      probe.style.backgroundColor = 'var(--lc-console-bg)';
      page.body.append(probe);
      const token = style(probe).backgroundColor;
      probe.remove();
      return { background: style(output).backgroundColor, token,
        face: style(output.querySelector(':scope > pre')).fontFamily.replace(/"/g, '') };
    })()`));
  }
  assert(consoles.every(sample => sample.background === sample.token && sample.face.startsWith('JuliaMono')) &&
    consoles[0].background !== consoles[1].background,
  `the output does not take the console's token of each theme in JuliaMono: ${JSON.stringify(consoles)}`);

  // After a run, the frame of the echo cell keeps the height of its card. An edit dims the value, shows the line under
  // it and gives the control the focus color. During a run of 2 s, the control reads "Running" and the last value
  // dims. After the run, the line is gone.
  const ace = `${cellDocument}.querySelector('.ace_editor').env.editor`;
  const runEcho = `${cellDocument}.querySelector('div.lcm-cell button').click()`;
  const echoState = `(() => {
    const page = ${cellDocument};
    const style = node => page.defaultView.getComputedStyle(node);
    const card = page.querySelector('div.lcm-cell');
    const output = card.querySelector(':scope > output');
    const pre = output.querySelector(':scope > pre');
    const note = output.querySelector(':scope > p');
    const control = card.querySelector('button');
    const probe = page.createElement('span');
    probe.style.color = 'var(--lc-focus)';
    page.body.append(probe);
    const focus = style(probe).color;
    probe.remove();
    return {
      frame: ${cellFrame}.getBoundingClientRect().height, card: card.getBoundingClientRect().height,
      note: !note.hidden && note.getBoundingClientRect().height > 0, opacity: Number(style(pre).opacity),
      control: control.firstElementChild.textContent, controlColor: style(control).color, focus,
      busy: page.querySelector('.lc-widget-shell').getAttribute('aria-busy'), text: pre.innerText,
      lines: pre.innerText.split('\\n').length,
      longest: Math.max(...pre.innerText.split('\\n').map(line => [...line].length)),
      lineHeight: parseFloat(style(pre).lineHeight), height: pre.getBoundingClientRect().height,
      cut: output.scrollHeight > output.clientHeight + 1, overflow: style(output).overflowY,
      fold: [card.querySelector(':scope > button[aria-expanded]')].map(fold => fold.hidden ? '' : fold.textContent)[0]
    };
  })()`;
  // A press of Shift+Enter that the gate repeated runs the cell once more.
  await waitUntil(devtools, `${echoState}.busy === 'false'`, 'the runs of Shift+Enter did not end', 30_000);
  const states = { ran: await evaluate(devtools, echoState) };
  assert(Math.abs(states.ran.frame - states.ran.card) <= 2 && !states.ran.note && states.ran.opacity === 1 &&
    states.ran.control === 'Run', `the echo cell after its run: ${JSON.stringify(states.ran)}`);
  await evaluate(devtools, `${ace}.setValue('sleep(2)\\n' + ${ace}.getValue(), 1)`);
  await waitUntil(devtools, `${echoState}.note`, 'an edit of the echo cell did not show the line under its value');
  states.edited = await evaluate(devtools, echoState);
  assert(states.edited.opacity < 1 && states.edited.controlColor === states.edited.focus,
    `the edited echo cell does not dim its value or color its control: ${JSON.stringify(states.edited)}`);
  await evaluate(devtools, runEcho);
  await waitUntil(devtools, `${echoState}.control === 'Running'`, 'the control does not read Running during a run');
  states.running = await evaluate(devtools, echoState);
  assert(states.running.busy === 'true' && states.running.opacity < 1,
    `the last value does not dim during a run: ${JSON.stringify(states.running)}`);
  await waitUntil(devtools, `${echoState}.busy === 'false'`, 'the run of 2 s did not end', 30_000);
  states.after = await evaluate(devtools, echoState);
  assert(!states.after.note && states.after.opacity === 1 && /\(R = 0\.05/.test(states.after.text) &&
    states.after.control === 'Run', `the echo cell after the run of its edit: ${JSON.stringify(states.after)}`);
  // Runs sent while a run of 2 s goes on each evaluate the text sent with them, in order. The control reads
  // "Running" until the last ends, and the final semicolon of a later text does not hide the value of an earlier run.
  await evaluate(devtools, `${ace}.setValue('order = Int[]; sleep(2); push!(order, 1)', 1)`);
  await evaluate(devtools, runEcho);
  await waitUntil(devtools, `${echoState}.busy === 'true'`, 'the first of three runs did not start');
  for (const source of ['sleep(2); push!(order, 2)', 'push!(order, 3);']) {
    await evaluate(devtools, `${ace}.setValue(${JSON.stringify(source)}, 1)`);
    await evaluate(devtools, runEcho);
  }
  await waitUntil(devtools, `/^1-element/.test(${echoState}.text) && ${echoState}.control === 'Running'`,
    'the value of the first of three runs did not show while the second ran', 30_000);
  states.queued = await evaluate(devtools, echoState);
  await waitUntil(devtools, `${echoState}.busy === 'false' && ${echoState}.text === ''`,
    'the third of three runs did not end with an empty output', 30_000);
  await evaluate(devtools, `${ace}.setValue('order', 1)`);
  await evaluate(devtools, runEcho);
  await waitUntil(devtools, `${echoState}.busy === 'false' && /^3-element/.test(${echoState}.text)`,
    'the cell did not show the vector of the three runs', 30_000);
  states.order = await evaluate(devtools, echoState);
  assert(/^3-element Vector\{Int64\}:\n 1\n 2\n 3$/.test(states.order.text.trim()),
    `the three runs did not each evaluate their own text in order: ${JSON.stringify(states.order.text)}`);

  // At 1280 × 720 the page gives its columns: no line of a 100 × 100 matrix wraps in the output. The page folds in a
  // frame no higher than its slot: the output does not scroll, and the control under it gives the lines it hides.
  await setViewport(devtools, 1280, 720);
  await evaluate(devtools, `${ace}.setValue('reshape(collect(1.0:10_000.0), 100, 100)', 1)`);
  await evaluate(devtools, runEcho);
  await waitUntil(devtools, `${echoState}.busy === 'false' && ${echoState}.text.startsWith('100×100')`,
    'the echo cell did not show the 100 × 100 matrix', 30_000);
  // The page counts the lines that it hides once its output has laid out, a frame after the text.
  await waitUntil(devtools, `${echoState}.fold !== ''`, 'the 100 × 100 matrix did not fold');
  states.matrix = await evaluate(devtools, echoState);
  states.matrix.free = await evaluate(devtools, `(() => {
    const viewport = ${cellFrame}.parentElement;
    const panel = viewport.parentElement;
    const style = getComputedStyle(panel);
    return panel.getBoundingClientRect().bottom - parseFloat(style.paddingBottom) - parseFloat(style.borderBottomWidth) -
      viewport.getBoundingClientRect().top;
  })()`);
  assert(Math.abs(states.matrix.height - states.matrix.lines * states.matrix.lineHeight) <= 1 &&
    states.matrix.cut && states.matrix.overflow === 'hidden' && /^⌄ \d+ more lines$/.test(states.matrix.fold) &&
    Math.abs(states.matrix.frame - states.matrix.free) <= 2,
  `the 100 × 100 matrix wraps, its frame passes its slot, or it does not fold: ${
    JSON.stringify({ ...states.matrix, text: '' })}`);
  // A click on the control unfolds the page over the slide, across its width within its margins. The whole matrix
  // shows, and the control folds the page back into its place. A change of slide folds it too.
  const fold = `${cellDocument}.querySelector('div.lcm-cell > button[aria-expanded]')`;
  const pressFold = async () => {
    const point = await evaluate(devtools, `(() => {
      const [frame, control] = [${cellFrame}.getBoundingClientRect(), ${fold}.getBoundingClientRect()];
      return { x: frame.x + control.x + control.width / 2, y: frame.y + control.y + control.height / 2 };
    })()`);
    for (const type of ['mousePressed', 'mouseReleased']) {
      await devtools.command("Input.dispatchMouseEvent", { type, ...point, button: "left", clickCount: 1,
        buttons: type === 'mousePressed' ? 1 : 0 });
    }
  };
  const placed = `(() => {
    const box = node => { const r = node.getBoundingClientRect(); return { top: r.top, bottom: r.bottom, left: r.left,
      width: r.width, height: r.height }; };
    const slide = Reveal.getCurrentSlide();
    return { frame: box(${cellFrame}), place: box(${cellFrame}.parentElement), slide: box(slide),
      margin: parseFloat(getComputedStyle(slide).paddingBottom), state: ${echoState} };
  })()`;
  await pressFold();
  await waitUntil(devtools, `${echoState}.fold === '⌃' && !${echoState}.cut`, 'a click on the control did not unfold the page');
  const unfolded = await evaluate(devtools, placed);
  unfolded.state.text = '';
  const { frame: over, place, slide, margin } = unfolded;
  assert(over.height > place.height + 1 && over.top >= slide.top + margin - 0.5 &&
    over.bottom <= slide.bottom - margin + 0.5 && Math.abs(over.left - slide.left - margin) <= 0.5 &&
    Math.abs(over.width - slide.width + 2 * margin) <= 0.5 && unfolded.state.overflow === 'auto',
  `the unfolded page does not lie over the slide across its width: ${JSON.stringify(unfolded)}`);
  const folded = `(() => { const s = ${placed}; return s.state.fold.startsWith('⌄') &&
    ['top', 'left', 'width', 'height'].every(side => Math.abs(s.frame[side] - s.place[side]) <= 0.5); })()`;
  await pressFold();
  await waitUntil(devtools, folded, 'a second click on the control did not fold the page into its place');
  await pressFold();
  await waitUntil(devtools, `${echoState}.fold === '⌃'`, 'a third click on the control did not unfold the page');
  await evaluate(devtools, `Reveal.next()`);
  await evaluate(devtools, `Reveal.prev()`);
  await waitUntil(devtools, folded, 'a change of slide did not fold the page');
  // In print, the placeholder of the echo cell holds its source and the matrix at the size of text at which they fit
  // its place on the printed page, and nothing in it scrolls. After the print, the placeholder has its own size again.
  await evaluate(devtools, `window.dispatchEvent(new Event('beforeprint'))`);
  await devtools.command("Emulation.setEmulatedMedia", { media: "print" });
  const printed = await evaluate(devtools, `(() => {
    const placeholder = ${cellFrame}.nextElementSibling;
    return { size: placeholder.style.fontSize, content: placeholder.firstElementChild.scrollHeight,
      place: placeholder.clientHeight, matrix: placeholder.textContent.split('100×100').length - 1,
      scrolls: [placeholder, ...placeholder.querySelectorAll('*')].filter(node => node.scrollHeight >
        node.clientHeight + 1 && ['auto', 'scroll'].includes(getComputedStyle(node).overflowY)).length };
  })()`);
  await devtools.command("Emulation.setEmulatedMedia", { media: "" });
  await evaluate(devtools, `window.dispatchEvent(new Event('afterprint'))`);
  assert(parseFloat(printed.size) < 1 && printed.content <= printed.place + 1 && printed.matrix === 1 &&
    printed.scrolls === 0, `the printed echo cell does not fit its place: ${JSON.stringify(printed)}`);
  assert(await evaluate(devtools, `${cellFrame}.nextElementSibling.style.fontSize === ''`),
    'the placeholder of the echo cell keeps the size of its print');
  await evaluate(devtools, `${ace}.setValue(${JSON.stringify(sourceBefore)}, 1)`);
  await evaluate(devtools, runEcho);
  await waitUntil(devtools, `${echoState}.busy === 'false' && /\\(R = 0\\.05/.test(${echoState}.text)`,
    'the echo cell did not compute R again from its source', 30_000);
  for (const state of Object.values(states)) state.text = state.text.split('\n')[0];
  const card = { cards, consoles, states, unfolded, printed };

  const geometry = [];
  for (const [width, height] of [[1280, 720], [1920, 1080], [1280, 1024], [1366, 768], [2560, 1080]]) {
    for (const index of [0, 1, 2, 3, 4, 5, 6, 8]) {
      await evaluate(devtools, `Reveal.slide(${index})`);
      geometry.push(await assertGeometry(devtools, width, height));
    }
  }

  await assertMathNotes({ devtools, evaluate, waitUntil, click, setViewport, assert });

  const focusResult = await evaluate(devtools, `(() => {
    const range = document.querySelector('#specimen-range');
    const slide = range.closest('.slides > section');
    const indices = Reveal.getIndices(slide);
    Reveal.slide(indices.h, indices.v || 0);
    range.focus();
    return {before: Reveal.getIndices(), value: Number(range.value)};
  })()`);
  await devtools.command("Input.dispatchKeyEvent", {
    type: "keyDown", key: "ArrowRight", code: "ArrowRight", windowsVirtualKeyCode: 39,
  });
  await devtools.command("Input.dispatchKeyEvent", {
    type: "keyUp", key: "ArrowRight", code: "ArrowRight", windowsVirtualKeyCode: 39,
  });
  const focusAfter = await evaluate(devtools, `({
    index: Reveal.getIndices(),
    value: Number(document.querySelector('#specimen-range').value),
    focused: document.activeElement === document.querySelector('#specimen-range')
  })`);
  assert(focusAfter.index.h === focusResult.before.h && focusAfter.index.v === focusResult.before.v,
    "Reveal stole an arrow key from a focused range control");
  assert(focusAfter.focused, "range control lost focus after its arrow key");
  assert(focusAfter.value > focusResult.value, "range control did not consume its arrow key");

  await evaluate(devtools, `document.activeElement?.blur()`);
  await devtools.command("Input.dispatchKeyEvent", {
    type: "keyDown", key: "l", code: "KeyL", windowsVirtualKeyCode: 76,
  });
  await devtools.command("Input.dispatchKeyEvent", {
    type: "keyUp", key: "l", code: "KeyL", windowsVirtualKeyCode: 76,
  });
  assert(await evaluate(devtools, `document.documentElement.classList.contains('lcm-pointer-enabled')`),
    "presentation pointer did not toggle");
  assert(await evaluate(devtools, `Reveal.getIndices().h === ${focusAfter.index.h}`),
    "L toggled the laser but also advanced the slide");
  assert(await evaluate(devtools, `document.querySelector('.lcm-deck-status button[aria-pressed="true"]')
    ?.textContent === 'Laser on · L'`), "laser state is not visible");

  // A frame of the slide shown that waits for its page shows in the status bar, and the laser stays usable meanwhile.
  // The gate opens the deck again and holds back the page of the probe, which the deck loads from its open. It then
  // turns the laser on and enters the slide of the probe.
  const probeUrl = await evaluate(devtools, `new URL(${probeFrame}.dataset.lcmSrc, document.baseURI).href`);
  await devtools.command("Fetch.enable", { patterns: [{ urlPattern: probeUrl }] });
  const pendingLiveRequest = devtools.once("Fetch.requestPaused");
  await navigate(devtools, deckUrl);
  await waitUntil(devtools, `document.documentElement?.dataset.lcmDeckReady === 'true'`,
    'the deck did not open again before the probe');
  const pausedLive = await pendingLiveRequest;
  for (const type of ["keyDown", "keyUp"]) {
    await devtools.command("Input.dispatchKeyEvent", { type, key: "l", code: "KeyL", windowsVirtualKeyCode: 76 });
  }
  const persistentBefore = await evaluate(devtools, `(() => {
    const frame = ${probeFrame};
    const slide = frame.closest('.slides > section');
    const indices = Reveal.getIndices(slide);
    Reveal.slide(indices.h, indices.v || 0);
    return {
      indices,
      src: frame.getAttribute('src')
    };
  })()`);
  assert(await evaluate(devtools, `${readiness}.startsWith('Loading live view…') &&
    document.documentElement.classList.contains('lcm-pointer-enabled') &&
    !document.querySelector('.lcm-deck-status button[aria-pressed]').disabled`),
    "live loading is not reported, or blocks the already usable laser");
  await devtools.command("Fetch.continueRequest", { requestId: pausedLive.requestId });
  await devtools.command("Fetch.disable");
  await waitUntil(devtools,
    `${probeFrame}?.contentDocument?.querySelector('.lc-presentation-probe')`,
    "Bonito canvas probe did not mount on first entry", coldStart);
  await waitUntil(devtools, `${readiness}.startsWith('Ready')`,
    "status did not report readiness after the child mounted");
  await evaluate(devtools, `${probeFrame}
    .contentWindow.__lcmPersistenceToken = 'retained'`);
  persistentBefore.session = await evaluate(devtools,
    `${probeFrame}
      .contentDocument.querySelector('.lc-presentation-probe').dataset.sessionId`);
  persistentBefore.src = await evaluate(devtools,
    `${probeFrame}.getAttribute('src')`);
  await evaluate(devtools, `Reveal.next()`);
  await evaluate(devtools, `Reveal.slide(${persistentBefore.indices.h}, ${persistentBefore.indices.v ?? 0})`);
  await waitUntil(devtools,
    `${probeFrame}?.contentWindow?.__lcmPersistenceToken === 'retained'`,
    "live frame identity was replaced during navigation");
  await waitUntil(devtools,
    `(() => {
      const root = ${probeFrame}?.contentDocument?.documentElement;
      return Number(root?.dataset.lcmDeckSlideEnterCount || 0) >= 1 && root.classList.contains('lcm-deck-visible');
    })()`,
    "child did not settle into its entered lifecycle state");
  const persistentAfter = await evaluate(devtools, `(() => {
    const frame = ${probeFrame};
    const child = frame.contentDocument;
    return {
      session: child.querySelector('.lc-presentation-probe').dataset.sessionId,
      src: frame.getAttribute('src'),
      event: child.documentElement.dataset.lcmDeckEvent,
      enterCount: Number(child.documentElement.dataset.lcmDeckSlideEnterCount || 0),
      visible: child.documentElement.classList.contains('lcm-deck-visible')
    };
  })()`);
  assert(persistentAfter.session === persistentBefore.session, "Bonito session identity changed");
  assert(persistentAfter.src === persistentBefore.src, "live frame source changed during navigation");
  assert(persistentAfter.enterCount >= 1 && persistentAfter.visible,
    `child did not receive slide lifecycle messages: ${JSON.stringify(persistentAfter)}`);

  // In the overview a frame lays out no more, and the plot keeps the canvas that it drew for its slide. The deck loads
  // the plot's frame in the order of the slides, and the plot has drawn once its frame loads no more.
  await waitUntil(devtools, `${plotFrame}.dataset.lcmState === 'ready' &&
    !document.querySelector('#persistent-live-viewport .lcm-live-loading')`,
  "the plot did not draw before the overview", coldStart);
  const plotCanvas = await evaluate(devtools, `(() => {
    const canvas = ${plotFrame}.contentDocument.querySelector('output canvas[data-lm-suppress-shortcuts]');
    return [canvas.width, canvas.height];
  })()`);
  await menuAction(devtools, 'overview');
  await waitUntil(devtools,
    `document.querySelector('.reveal')?.classList.contains('overview') &&
      document.documentElement.classList.contains('lcm-overview-active')`,
    "overview mode did not activate");
  const overviewResult = await evaluate(devtools, `(() => {
    const slides = Array.from(document.querySelectorAll('.slides > section'));
    const frames = Array.from(document.querySelectorAll('.lcm-live-viewport iframe'));
    const placeholders = Array.from(document.querySelectorAll('.lcm-live-placeholder'));
    return {
      slides: slides.length,
      visibleSlides: slides.filter(slide => getComputedStyle(slide).display !== 'none').length,
      hiddenFrames: frames.filter(frame => getComputedStyle(frame).display === 'none').length,
      visiblePlaceholders: placeholders.filter(node => getComputedStyle(node).display !== 'none').length,
      warning: Boolean(document.querySelector('.lcm-deck-warning'))
    };
  })()`);
  assert(overviewResult.visibleSlides === overviewResult.slides,
    `overview omitted slides: ${JSON.stringify(overviewResult)}`);
  assert(overviewResult.hiddenFrames === overviewResult.visiblePlaceholders,
    `overview did not replace every live frame: ${JSON.stringify(overviewResult)}`);
  assert(!overviewResult.warning, "overview raised a false transformed-ancestor warning");
  assert(await evaluate(devtools, `(() => {
    const r = Reveal.getCurrentSlide().getBoundingClientRect();
    const s = getComputedStyle(document.querySelector('.reveal .slides'));
    return r.width > 100 && r.height > 50 && r.left >= 0 && r.top >= 0 &&
      r.right <= innerWidth && r.bottom <= innerHeight - 34 && s.overflow === 'visible';
  })()`), "current overview thumbnail is clipped or the neighbors are hidden");
  // Select a visible neighboring thumbnail with a real mouse click, then return
  // to the probe to check that neither operation remounts its session.
  await click(devtools, '.slides > section:nth-child(7)');
  await waitUntil(devtools, '!Reveal.isOverview() && Reveal.getIndices().h === 6',
    'clicking an overview thumbnail did not navigate and close overview');
  await evaluate(devtools, `Reveal.slide(${persistentBefore.indices.h})`);
  await menuAction(devtools, 'overview');

  await evaluate(devtools, `Reveal.toggleOverview()`);
  await waitUntil(devtools,
    `!document.querySelector('.reveal')?.classList.contains('overview') &&
      !document.documentElement.classList.contains('lcm-overview-active') &&
      !document.documentElement.classList.contains('lcm-viewport-settling')`,
    "overview mode did not restore the audience layout");
  const restoredOverview = await evaluate(devtools, `(() => {
    const stage = document.querySelector('.reveal .slides').getBoundingClientRect();
    const slide = Reveal.getCurrentSlide();
    const box = slide.getBoundingClientRect();
    const frame = slide.querySelector('iframe');
    return {
      warning: Boolean(document.querySelector('.lcm-deck-warning')),
      display: getComputedStyle(slide).display,
      frameVisible: frame && getComputedStyle(frame).visibility === 'visible' &&
        getComputedStyle(frame).display !== 'none',
      placeholderHidden: getComputedStyle(slide.querySelector('.lcm-live-placeholder')).display === 'none',
      retained: frame?.contentWindow?.__lcmPersistenceToken,
      stage: { left: stage.left, top: stage.top, width: stage.width, height: stage.height },
      slide: { left: box.left, top: box.top, width: box.width, height: box.height,
        transform: getComputedStyle(slide).transform },
      aligned: Math.abs(box.left - stage.left) <= 2 && Math.abs(box.top - stage.top) <= 2 &&
        Math.abs(box.width - stage.width) <= 2 && Math.abs(box.height - stage.height) <= 2
    };
  })()`);
  assert(!restoredOverview.warning && restoredOverview.display === "grid" &&
    restoredOverview.frameVisible && restoredOverview.placeholderHidden &&
    restoredOverview.retained === "retained" && restoredOverview.aligned,
    `overview exit did not restore the live slide: ${JSON.stringify(restoredOverview)}`);
  const plotAfterOverview = await entered('#persistent-live-viewport');
  assert(!plotAfterOverview.loading && !plotAfterOverview.spinner &&
    JSON.stringify(plotAfterOverview.size) === JSON.stringify(plotCanvas) &&
    [0, 1].every(n => Math.abs(plotAfterOverview.box[n] - plotAfterOverview.place[n]) <= 1),
  `the plot did not keep its canvas of ${JSON.stringify(plotCanvas)} through the overview: ` +
    JSON.stringify(plotAfterOverview));
  await evaluate(devtools, `Reveal.slide(${persistentBefore.indices.h})`);

  // During a print, the placeholder of the probe holds the image of its canvas, which the page gave within the message
  // of the print. After it, the placeholder holds its line again.
  const printLifecycle = await evaluate(devtools, `(() => {
    window.dispatchEvent(new Event('beforeprint'));
    const frame = ${probeFrame};
    const during = {
      printing: document.documentElement.classList.contains('lcm-printing'),
      hidden: getComputedStyle(frame).display === 'none',
      placeholder: getComputedStyle(frame.nextElementSibling).display !== 'none',
      image: !!frame.nextElementSibling.querySelector('output img[src^="data:image/png"]')
    };
    window.dispatchEvent(new Event('afterprint'));
    return {
      during,
      restored: !document.documentElement.classList.contains('lcm-printing') &&
        !document.documentElement.classList.contains('lcm-static-live') &&
        frame.contentWindow.__lcmPersistenceToken === 'retained' &&
        !frame.nextElementSibling.querySelector('output') &&
        frame.nextElementSibling.textContent.includes('The value of this cell shows on the live slide.')
    };
  })()`);
  assert(printLifecycle.during.printing && printLifecycle.during.hidden &&
    printLifecycle.during.placeholder && printLifecycle.during.image && printLifecycle.restored,
    `browser print lifecycle is not reversible: ${JSON.stringify(printLifecycle)}`);

  await waitUntil(devtools,
    `!document.documentElement.classList.contains('lcm-viewport-settling')`,
    "deck did not settle after returning to the canvas slide");

  const clicks = [];
  let clickTarget;
  for (const [width, height] of [[1280, 720], [1920, 1080]]) {
    await setViewport(devtools, width, height);
    // The status line of the probe shows over its canvas, the page of the probe does not scroll, and the bottom row of
    // the canvas, where the probe draws its outline, lies within the frame.
    const probeBox = await evaluate(devtools, `(() => {
      const page = ${probeFrame}.contentDocument;
      const root = page.documentElement;
      const canvas = page.querySelector('.lc-presentation-probe canvas').getBoundingClientRect();
      const status = page.querySelector('.lc-presentation-probe output');
      const line = status.getBoundingClientRect();
      return {
        status: status.textContent, display: getComputedStyle(status).display,
        line: [line.left, line.top, line.right, line.bottom],
        canvas: [canvas.left, canvas.top, canvas.right, canvas.bottom],
        scroll: [root.scrollWidth - root.clientWidth, root.scrollHeight - root.clientHeight],
        frame: [root.clientWidth, root.clientHeight]
      };
    })()`);
    const [left, top, right, bottom] = probeBox.canvas;
    const line = probeBox.line;
    assert(probeBox.display !== "none" && line[2] > line[0] && line[3] > line[1] &&
      line[0] >= left && line[1] >= top && line[2] <= right && line[3] <= bottom,
      `the status line of the probe is not over its canvas at ${width} × ${height}: ${JSON.stringify(probeBox)}`);
    assert(probeBox.scroll.every(rest => rest === 0),
      `the page of the probe scrolls at ${width} × ${height}: ${JSON.stringify(probeBox)}`);
    assert(bottom <= probeBox.frame[1] && right <= probeBox.frame[0],
      `the canvas of the probe passes its frame at ${width} × ${height}: ${JSON.stringify(probeBox)}`);
    clickTarget = await evaluate(devtools, `(() => {
      const frame = ${probeFrame};
      const frameBox = frame.getBoundingClientRect();
      const probe = frame.contentDocument.querySelector('.lc-presentation-probe');
      delete probe.dataset.lastX;
      const box = probe.querySelector('canvas').getBoundingClientRect();
      return {
        x: frameBox.left + box.left + box.width * 0.73,
        y: frameBox.top + box.top + box.height * 0.41,
        localX: box.width * 0.73,
        localY: box.height * 0.41
      };
    })()`);
    await devtools.command("Input.dispatchMouseEvent", {
      type: "mousePressed", x: clickTarget.x, y: clickTarget.y,
      button: "left", buttons: 1, clickCount: 1,
    });
    await devtools.command("Input.dispatchMouseEvent", {
      type: "mouseReleased", x: clickTarget.x, y: clickTarget.y,
      button: "left", buttons: 0, clickCount: 1,
    });
    await waitUntil(devtools,
      `Boolean(${probeFrame}?.contentDocument?.querySelector('.lc-presentation-probe')?.dataset.lastX)`,
      `visible canvas click did not reach the Bonito child at ${width} × ${height}`);
    const clickResult = await evaluate(devtools, `(() => {
      const probe = ${probeFrame}
        .contentDocument.querySelector('.lc-presentation-probe');
      return {x: Number(probe.dataset.lastX), y: Number(probe.dataset.lastY)};
    })()`);
    assert(Math.abs(clickResult.x - clickTarget.localX) <= 2,
      `canvas x coordinate drifted by ${Math.abs(clickResult.x - clickTarget.localX)} px at ${width} × ${height}`);
    assert(Math.abs(clickResult.y - clickTarget.localY) <= 2,
      `canvas y coordinate drifted by ${Math.abs(clickResult.y - clickTarget.localY)} px at ${width} × ${height}`);
    clicks.push({viewport: `${width} × ${height}`, ...clickResult});
  }

  await devtools.command("Input.dispatchMouseEvent", { type: "mouseMoved",
    x: clickTarget.x, y: clickTarget.y });
  const pointerResult = await evaluate(devtools, `(() => {
    const pointer = document.querySelector('.lcm-pointer');
    return {x: parseFloat(pointer.style.left), y: parseFloat(pointer.style.top)};
  })()`);
  assert(Math.abs(pointerResult.x - clickTarget.x) <= 2 &&
    Math.abs(pointerResult.y - clickTarget.y) <= 2, "laser did not track inside the live iframe");
  // A focused canvas forwards L to the deck; a focused editor must keep it.
  await devtools.command("Input.dispatchKeyEvent", {
    type: "keyDown", key: "l", code: "KeyL", windowsVirtualKeyCode: 76,
  });
  await devtools.command("Input.dispatchKeyEvent", {
    type: "keyUp", key: "l", code: "KeyL", windowsVirtualKeyCode: 76,
  });
  assert(await evaluate(devtools, `Reveal.getIndices().h === ${persistentBefore.indices.h} &&
    !document.documentElement.classList.contains('lcm-pointer-enabled')`),
    "focused-canvas L failed to toggle, or navigated the deck");
  await evaluate(devtools, `(() => {
    const child = ${probeFrame}.contentDocument;
    const input = child.createElement('input'); input.id = 'test-editor';
    child.body.append(input); input.focus();
  })()`);
  await devtools.command("Input.dispatchKeyEvent", {
    type: "keyDown", key: "l", code: "KeyL", windowsVirtualKeyCode: 76, text: "l",
  });
  await devtools.command("Input.dispatchKeyEvent", {
    type: "keyUp", key: "l", code: "KeyL", windowsVirtualKeyCode: 76,
  });
  assert(await evaluate(devtools, `${probeFrame}
    .contentDocument.querySelector('#test-editor').value === 'l' &&
    Reveal.getIndices().h === ${persistentBefore.indices.h} &&
    !document.documentElement.classList.contains('lcm-pointer-enabled')`),
    "presentation hotkeys intercepted text input");
  await evaluate(devtools, `${probeFrame}
    .contentDocument.querySelector('#test-editor').remove(); document.body.focus()`);

  for (const theme of ["dark", "light"]) {
    await evaluate(devtools, `(() => {
      const select = document.querySelector('[data-lcm-theme-selector]');
      select.value = ${JSON.stringify(theme)}; select.dispatchEvent(new Event('change'));
    })()`);
    await waitUntil(devtools, `${probeFrame}
      .contentDocument.documentElement.dataset.lcmResolvedTheme === ${JSON.stringify(theme)}`,
      "theme selector did not synchronize the live child");
    assert(await evaluate(devtools, `(() => {
      const root = getComputedStyle(document.documentElement);
      const child = getComputedStyle(${probeFrame}
        .contentDocument.documentElement);
      return root.getPropertyValue('--lc-bg') === child.getPropertyValue('--lc-bg') &&
        document.documentElement.dataset.lcmResolvedTheme === ${JSON.stringify(theme)};
    })()`), `the frame of the probe does not take the ${theme} background of the deck`);
  }

  // Exercise Chrome's real beforeprint/afterprint path, not just synthetic events.
  await devtools.command("Page.printToPDF", { printBackground: true, preferCSSPageSize: true });
  await waitUntil(devtools, `!document.documentElement.classList.contains('lcm-printing') &&
    ${probeFrame}
      .contentWindow.__lcmPersistenceToken === 'retained'`, "Chrome printing did not restore the live session");

  // The Run control of a cell evaluates its source with the definitions of the cell before it.
  const cellText = `${cellFrame}?.contentDocument?.querySelector('.lc-widget-shell')?.innerText ?? ''`;
  const runCell = `${cellFrame}.contentDocument.querySelector('div.lcm-cell button')?.click()`;
  const cellRuns = `!!${cellFrame}?.contentDocument?.querySelector('div.lcm-cell button')`;
  await evaluate(devtools, `Reveal.slide(Reveal.getIndices(document.querySelector('#balanced-evidence')).h)`);
  const computed = `/\\(R = 0\\.05/.test(${cellText})`;
  // The page drops a click on Run that comes before its session connects. The gate clicks Run every 5 s until R shows.
  const computeR = async message => {
    for (const deadline = Date.now() + 60_000; Date.now() < deadline;) {
      await evaluate(devtools, runCell);
      try { return await waitUntil(devtools, computed, message, 5_000); } catch (_) { /* Click Run again. */ }
    }
    throw new Error(message);
  };
  await waitUntil(devtools, cellRuns, 'the cell of the balanced slide shows no Run button', coldStart);
  await computeR('the cell did not compute R from the Z of the cell before it');
  const cell = await evaluate(devtools, cellText);

  // The slider of the plot's cell changes the earth resistivity, and the plot draws again.
  await evaluate(devtools, `Reveal.slide(Reveal.getIndices(document.querySelector('#persistent-live-viewport')).h)`);
  await waitUntil(devtools, `${plotFrame}?.contentDocument?.querySelector('canvas')
    ?.getBoundingClientRect().height > 50 && !!${plotFrame}.contentDocument.querySelector('input[type=range]')`,
    'the plot did not draw', coldStart);
  await waitUntil(devtools, `!document.documentElement.classList.contains('lcm-viewport-settling')`,
    'the deck did not settle on the plot');
  // The screenshot holds the plot's canvas alone, where the frame shows it: not the label, nor the slider.
  const plotBox = await evaluate(devtools, `(() => {
    const frame = ${plotFrame};
    const outer = frame.getBoundingClientRect();
    const canvas = frame.contentDocument.querySelector('canvas').getBoundingClientRect();
    const left = Math.max(outer.left, outer.left + frame.clientLeft + canvas.left);
    const top = Math.max(outer.top, outer.top + frame.clientTop + canvas.top);
    const right = Math.min(outer.right, outer.left + frame.clientLeft + canvas.right);
    const bottom = Math.min(outer.bottom, outer.top + frame.clientTop + canvas.bottom);
    return {x: left, y: top, width: right - left, height: bottom - top, scale: 1};
  })()`);
  assert(plotBox.width > 50 && plotBox.height > 50, `the plot's canvas shows ${plotBox.width} × ${plotBox.height} px`);
  const plotPixels = async () =>
    (await devtools.command("Page.captureScreenshot", { format: "png", clip: plotBox })).data;
  const plotBefore = await plotPixels();
  const labelBefore = await evaluate(devtools, `${plotFrame}.contentDocument.querySelector('label').textContent`);
  await evaluate(devtools, `(() => {
    const input = ${plotFrame}.contentDocument.querySelector('input[type=range]');
    input.value = input.valueAsNumber === 1 ? input.max : 1;
    input.dispatchEvent(new Event('input', { bubbles: true }));
  })()`);
  await waitUntil(devtools, `${plotFrame}.contentDocument.querySelector('label').textContent !==
    ${JSON.stringify(labelBefore)}`, 'the slider did not change the resistivity of the cell', 30_000);
  const deadline = Date.now() + 30_000;
  let plotAfter = await plotPixels();
  while (plotAfter === plotBefore && Date.now() < deadline) {
    await new Promise(resolve => setTimeout(resolve, 250));
    plotAfter = await plotPixels();
  }
  assert(plotAfter !== plotBefore, 'the slider did not draw the plot again');
  const slider = {before: labelBefore,
    after: await evaluate(devtools, `${plotFrame}.contentDocument.querySelector('label').textContent`)};

  // The plot's cell has no card, and its control shows only under the pointer. Its frame takes the height of its slot
  // from the title to the card under it.
  const plotControl = `${plotFrame}.contentDocument.defaultView.getComputedStyle(
    ${plotFrame}.contentDocument.querySelector('.lc-widget-shell > button')).opacity`;
  await devtools.command("Input.dispatchMouseEvent", { type: "mouseMoved", x: 2, y: 2 });
  const plotCell = await evaluate(devtools, `(() => {
    const frame = ${plotFrame};
    const viewport = frame.parentElement;
    const previous = viewport.previousElementSibling;
    const box = frame.getBoundingClientRect();
    return {
      card: !!frame.contentDocument.querySelector('div.lcm-cell'), control: ${plotControl}, frame: box.height,
      free: viewport.nextElementSibling.getBoundingClientRect().top - previous.getBoundingClientRect().bottom -
        parseFloat(getComputedStyle(previous).marginBottom),
      x: box.x + box.width / 2, y: box.y + box.height / 2
    };
  })()`);
  assert(!plotCell.card && plotCell.control === '0' && Math.abs(plotCell.frame - plotCell.free) <= 2,
    `the plot's cell shows a card or its control without the pointer, or its frame does not take the height of ` +
    `its slot above the card: ${JSON.stringify(plotCell)}`);
  await devtools.command("Input.dispatchMouseEvent", { type: "mouseMoved", x: plotCell.x, y: plotCell.y });
  await waitUntil(devtools, `${plotControl} === '1'`, 'the control of the plot does not show under the pointer');
  await devtools.command("Input.dispatchMouseEvent", { type: "mouseMoved", x: 2, y: 2 });

  // A run again of the plot's cell keeps its last canvas until the new one has drawn. At each animation frame, the
  // place of the canvas shows the copy of the last canvas or a canvas without WGLMakie's spinner, at the size of the
  // last canvas, and the page does not scroll.
  await evaluate(devtools, `(() => {
    const page = ${plotFrame}.contentDocument, root = page.scrollingElement;
    const old = page.querySelector('output canvas'), box = old.getBoundingClientRect();
    const state = window.__rerun = { frames: 0, copies: 0, faults: [], done: false };
    const sized = shown => { const r = shown.getBoundingClientRect();
      return Math.abs(r.width - box.width) <= 1 && Math.abs(r.height - box.height) <= 1; };
    const sample = () => {
      const copy = page.querySelector('.lc-widget-shell > canvas'), canvas = page.querySelector('output canvas');
      const spinner = page.querySelector('output .wglmakie-spinner');
      const fault = copy ? (sized(copy) ? '' : 'the copy has another size') : !canvas ? 'no canvas' :
        spinner ? 'the spinner' : sized(canvas) ? '' : 'the canvas has another size';
      const scrolls = root.scrollWidth > root.clientWidth || root.scrollHeight > root.clientHeight;
      if (fault || scrolls) state.faults.push([state.frames, fault, scrolls ? 'the page scrolls' : '']);
      state.frames++;
      if (copy) state.copies++;
      state.done = canvas !== old && !copy && !spinner && page.querySelector('.lc-widget-shell')
        .getAttribute('aria-busy') === 'false';
      if (!state.done) requestAnimationFrame(sample);
    };
    requestAnimationFrame(sample);
    page.querySelector('.lc-widget-shell > button').click();
  })()`);
  await waitUntil(devtools, `window.__rerun.done`, 'the plot did not draw again after Run again', 60_000);
  const rerun = await evaluate(devtools, `window.__rerun`);
  assert(rerun.copies > 0 && rerun.faults.length === 0,
    `a run again of the plot's cell shows its place without a drawn canvas, at another size, or scrolls: ` +
    JSON.stringify(rerun));

  // After kill -9 of the process, the status bar says so within 5 s, and the slides, the math notes and the laser still
  // work. The restart starts one process again, and it brings the cells back.
  const worker = `pgrep -P ${serverPid} -f 'PlaygroundWorker .*--prefix /presentations/specimen/live'`;
  const workers = execSync(worker).toString().trim().split("\n");
  assert(workers.length === 1, `the specimen has ${workers.length} processes, not one`);
  await evaluate(devtools, `${cellFrame}.contentWindow.__lcmPersistenceToken = 'before-restart'`);
  const killedAt = Date.now();
  execSync(`kill -9 ${workers[0]}`);
  await waitUntil(devtools, `${readiness}.includes('Julia stopped')`,
    'the status bar did not say "Julia stopped" within 5 s of kill -9', 5_000);
  const stoppedAfter = (Date.now() - killedAt) / 1000;
  const slideBefore = await evaluate(devtools, `Reveal.getIndices().h`);
  await evaluate(devtools, `Reveal.next()`);
  assert(await evaluate(devtools, `Reveal.getIndices().h`) === slideBefore + 1,
    'the slides did not turn after the process stopped');
  await evaluate(devtools, `Reveal.slide(Reveal.getIndices(document.querySelector('#balanced-evidence')).h)`);
  await click(devtools, '#impedance-imag');
  await waitUntil(devtools, `!document.querySelector('.lcm-math-callout').hidden &&
    document.querySelector('.lcm-math-callout').textContent.includes('Imaginary part of impedance')`,
    'the math note did not open after the process stopped');
  await click(devtools, '#impedance-imag');
  await evaluate(devtools, `document.activeElement?.blur()`);
  for (const laser of [true, false]) {
    await devtools.command("Input.dispatchKeyEvent", {
      type: "keyDown", key: "l", code: "KeyL", windowsVirtualKeyCode: 76,
    });
    await devtools.command("Input.dispatchKeyEvent", {
      type: "keyUp", key: "l", code: "KeyL", windowsVirtualKeyCode: 76,
    });
    assert(await evaluate(devtools, `document.documentElement.classList.contains('lcm-pointer-enabled')`) === laser,
      `L did not turn the laser ${laser ? 'on' : 'off'} after the process stopped`);
  }
  assert(await evaluate(devtools, `[...document.querySelectorAll('.lcm-deck-status button')]
      .some(button => button.textContent === 'Restart Julia' && !button.hidden)`),
    'the stopped process shows no restart button');
  // The restart happens on the plot's slide, whose frames load again and take the server's page while the process
  // starts. The deck leaves that slide before the process runs: its frames then wait for the pages of their cells with
  // the slide laid out, unseen, and the slide shows its figure as drawn when it enters again.
  await evaluate(devtools, `Reveal.slide(Reveal.getIndices(document.querySelector('#persistent-live-viewport')).h)`);
  await evaluate(devtools, `[...document.querySelectorAll('.lcm-deck-status button')]
    .find(button => button.textContent === 'Restart Julia').click()`);
  await waitUntil(devtools, `${plotFrame}.dataset.lcmState === 'ready' &&
    ${plotFrame}.contentDocument?.querySelector('.lc-widget-shell') &&
    !${plotFrame}.contentDocument.querySelector('.lc-widget-shell output')`,
  "the plot's frame did not take the server's page while the process started", coldStart);
  await evaluate(devtools, `Reveal.slide(0)`);
  await waitUntil(devtools, `${readiness}.includes('Julia running')`,
    'the restart did not bring the process back', coldStart);
  await waitUntil(devtools, `${plotFrame}.dataset.lcmState === 'ready' &&
    ${plotFrame}.contentDocument.querySelector('output canvas[data-lm-suppress-shortcuts]') &&
    getComputedStyle(document.querySelector('#persistent-live-viewport')).display === 'none'`,
  "the plot's frame did not load the page of its cell with its slide laid out, unseen", coldStart);
  const plotAfterRestart = await entered('#persistent-live-viewport');
  assert(!plotAfterRestart.loading && !plotAfterRestart.spinner && plotAfterRestart.box[0] > 0 &&
    [0, 1].every(n => Math.abs(plotAfterRestart.box[n] - plotAfterRestart.place[n]) <= 1),
  `the plot's slide, left while the process started, did not show its figure as drawn: ` +
    JSON.stringify(plotAfterRestart));
  const restarted = execSync(worker).toString().trim().split("\n");
  assert(restarted.length === 1 && restarted[0] !== workers[0],
    `after the restart the specimen has the processes ${restarted.join(", ")}; the killed one was ${workers[0]}`);
  await evaluate(devtools, `Reveal.slide(Reveal.getIndices(document.querySelector('#balanced-evidence')).h)`);
  await waitUntil(devtools, `${cellFrame}.contentWindow.__lcmPersistenceToken !== 'before-restart' &&
    ${cellRuns} && !${computed}`, 'the cell did not load again from the restarted process', coldStart);
  await computeR('the restarted cell did not compute R');
  const restart = {killed: workers[0], restarted: restarted[0], stoppedAfter};

  const audienceReport = {
    ahead: { waited: ahead.waited, loads: ahead.loads.map(({ route, waiting }) => [route, waiting]) },
    geometryChecks: geometry.length,
    viewports: [...new Set(geometry.map(sample =>
      sample.viewport.width + " × " + sample.viewport.height))],
    focus: focusAfter,
    persistence: persistentAfter,
    clicks,
    card,
    cell,
    slider,
    plotCell,
    rerun: { frames: rerun.frames, copies: rerun.copies },
    restart,
  };

  // The deck opens on its first slide and loads its frames from then on. The PDF menu brings every cell to its value
  // before the preview opens, and the status bar counts the cells left meanwhile. The preview holds each cell's value
  // in its placeholder. Chrome prints the preview, then the deck that E returns to, while the gate holds back the
  // pages of its cells: its placeholders take the answers that the tab keeps.
  const pdfs = {};
  const print = async name => {
    const pdf = await devtools.command("Page.printToPDF", { printBackground: true, preferCSSPageSize: true });
    if (process.env.LCM_PRESENTATION_ARTIFACTS) {
      await writeFile(`${process.env.LCM_PRESENTATION_ARTIFACTS}/${name}`, Buffer.from(pdf.data, "base64"));
    }
  };
  const within = async (event, timeout, message) => {
    let timer;
    try {
      return await Promise.race([event, new Promise((_, reject) => {
        timer = setTimeout(() => reject(new Error(message)), timeout);
      })]);
    } finally { clearTimeout(timer); }
  };
  // The preview has opened once the main frame has navigated to its address and loaded it. A load event alone is no
  // sign of it: the deck's own comes once the pages of its first frames have loaded, which can be after the PDF menu.
  const previewOpened = async () => {
    for (;;) {
      const { frame } = await devtools.once("Page.frameNavigated");
      if (!frame.parentId && new URL(frame.url).searchParams.has('lcm-print')) break;
    }
    await devtools.once("Page.loadEventFired");
  };
  const firstSlide = `document.documentElement?.dataset.lcmDeckReady === 'true' && Reveal.getIndices().h === 0`;
  // The cells of a process that has just started reach their values together, once WGLMakie has loaded. The gate holds
  // back the page of the probe, which the deck loads from its open, until the status bar gives it as the one cell left.
  await devtools.command("Fetch.enable", { patterns: [{ urlPattern: probeUrl }] });
  const probePaused = devtools.once("Fetch.requestPaused");
  await navigate(devtools, deckUrl);
  await waitUntil(devtools, `${firstSlide} && ${readiness}.includes('Julia running')`,
    'the deck did not open on its first slide with its process running', coldStart);
  const pausedProbe = await within(probePaused, coldStart, 'the deck did not load the page of the probe');
  await evaluate(devtools, `(() => {
    const status = document.querySelector('.lcm-deck-status output');
    const seen = [];
    new MutationObserver(() => {
      if (seen.at(-1) !== status.textContent) seen.push(status.textContent);
      sessionStorage.setItem('lcm-gate-countdown', JSON.stringify(seen));
    }).observe(status, { childList: true, characterData: true, subtree: true });
  })()`);
  const previewLoaded = previewOpened();
  await menuAction(devtools, 'togglePdfExport');
  await waitUntil(devtools, `/· 1 of 5 cells left/.test(${readiness})`,
    'the status bar did not count down to the one cell held back', coldStart);
  await devtools.command("Fetch.continueRequest", { requestId: pausedProbe.requestId });
  await devtools.command("Fetch.disable");
  await within(previewLoaded, coldStart, 'the PDF menu did not open the preview');
  await waitUntil(devtools, `document.documentElement?.dataset.lcmDeckMode === 'static'`,
    'the actual PDF menu action did not open static preview');
  assert(await evaluate(devtools, `location.search.includes('lcm-print') &&
    !document.querySelector('.pdf-page')`), 'PDF menu invoked competing Reveal pagination');
  pdfs.countdown = (await evaluate(devtools, `JSON.parse(sessionStorage.getItem('lcm-gate-countdown') ?? '[]')`))
    .map(text => text.match(/· (\d+) of (\d+) cells left/)).filter(Boolean).map(([, left, all]) => [+left, +all]);
  assert(pdfs.countdown.length && pdfs.countdown.every(([left, all], n) => left <= all &&
    (n === 0 || left <= pdfs.countdown[n - 1][0])) && pdfs.countdown.at(-1)[0] === 1,
  `the status bar did not count the cells down to the probe before the preview: ${JSON.stringify(pdfs.countdown)}`);
  pdfs.preview = await evaluate(devtools, `({ status: ${readiness}, outputs: [...document.querySelectorAll(
    '.lcm-live-placeholder')].map(node => node.querySelector(':scope output')?.innerText.trim().split('\\n')[0]) })`);
  assert(pdfs.preview.status === 'PDF preview' && pdfs.preview.outputs.every(line => line !== undefined),
    `the preview did not open with every cell at its value: ${JSON.stringify(pdfs.preview)}`);
  // The image of the probe's canvas lies within the probe, so the outline of the canvas shows on its four sides. The
  // offsets are those of the layout, before the scale of the page.
  pdfs.probe = await evaluate(devtools, `(() => {
    const probe = document.querySelector('#full-canvas-live-cell .lcm-live-placeholder .lc-presentation-probe');
    const image = probe.querySelector('img');
    return { box: [probe.clientWidth, probe.clientHeight],
      image: [image.offsetLeft, image.offsetTop, image.offsetWidth, image.offsetHeight] };
  })()`);
  const [imageLeft, imageTop, imageWidth, imageHeight] = pdfs.probe.image;
  assert(imageLeft >= 0 && imageTop >= 0 && imageLeft + imageWidth <= pdfs.probe.box[0] &&
    imageTop + imageHeight <= pdfs.probe.box[1],
    `the image of the probe passes the probe in the preview: ${JSON.stringify(pdfs.probe)}`);
  await print("preview-print.pdf");

  // WGLMakie fetches the data of a figure's scene once the frame of the figure is ready and shows its output. From the
  // return to the deck, the gate holds these fetches of the plot and of the figure of a fixed size until every other
  // cell shows its value and the status bar counts those two cells as the cells left, or the preview opens: the outputs
  // of the figures are there, and neither figure has drawn. While Chrome prints the deck, the gate also holds back the
  // pages of its cells. Every other fetch goes on.
  const sceneRoutes = await evaluate(devtools, `['#persistent-live-viewport', '#a-figure-of-a-fixed-size']
    .map(slide => document.querySelector(slide + ' iframe').dataset.lcmSrc)`);
  await devtools.command("Fetch.enable", {
    patterns: [{ urlPattern: '*/live/cells/*' }, { urlPattern: '*/live/assets/*.bin' }] });
  const scenes = [], cellPages = [];
  let holding = true, printing = true, previewOpen = false;
  const release = requestId => devtools.command("Fetch.continueRequest", { requestId })
    .catch(() => { /* The preview has replaced the page of the request. */ });
  const scene = async ({ requestId, frameId, request }) => {
    if (!request.url.endsWith('.bin')) {
      if (printing) cellPages.push(requestId);
      else release(requestId);
      return;
    }
    const frames = [];
    const walk = node => { frames.push(node.frame); (node.childFrames ?? []).forEach(walk); };
    walk((await devtools.command("Page.getFrameTree")).frameTree);
    const url = frames.find(frame => frame.id === frameId)?.url ?? '';
    const route = sceneRoutes.find(route => url.endsWith('/' + route));
    const ready = route && await evaluate(devtools,
      `document.querySelector('iframe[data-lcm-src="${route}"]')?.dataset.lcmState === 'ready'`).catch(() => false);
    if (holding && ready) scenes.push(requestId);
    else release(requestId);
  };
  const held = (async () => {
    while (!previewOpen) {
      const paused = await Promise.race([devtools.once("Fetch.requestPaused"),
        new Promise(resolve => setTimeout(resolve, 250))]);
      if (paused) scene(paused);
    }
  })();
  // The pages of the deck's first frames, held here, can delay its load event, as for `navigate`.
  const deckLoaded = devtools.once("Page.domContentEventFired");
  for (const type of ["keyDown", "keyUp"]) {
    await devtools.command("Input.dispatchKeyEvent", { type, key: "e", code: "KeyE", windowsVirtualKeyCode: 69 });
  }
  await within(deckLoaded, 15_000, 'E did not return from the preview to the deck');
  await waitUntil(devtools, firstSlide, 'E did not return to the first slide of the deck');
  await print("direct-print.pdf");
  printing = false;
  cellPages.splice(0).forEach(release);
  const figuresPreview = previewOpened().then(() => { previewOpen = true; });
  await menuAction(devtools, 'togglePdfExport');
  for (const deadline = Date.now() + coldStart; !previewOpen;) {
    const left = `/· ${sceneRoutes.length} of \\d+ cells left/.test(${readiness}) &&
      [...document.querySelectorAll('iframe[data-lcm-src]')]
        .filter(frame => !${JSON.stringify(sceneRoutes)}.includes(frame.dataset.lcmSrc))
        .every(frame => frame.contentDocument?.querySelector('.lc-widget-shell output > :not([hidden])'))`;
    if (await evaluate(devtools, left).catch(() => false)) break;
    assert(Date.now() < deadline, 'the status bar did not count the two figures as the cells left');
    await new Promise(resolve => setTimeout(resolve, 75));
  }
  holding = false;
  scenes.splice(0).forEach(release);
  await within(figuresPreview, coldStart, 'the PDF menu did not open the preview from the first slide');
  await held;
  await devtools.command("Fetch.disable");
  await waitUntil(devtools, `document.documentElement?.dataset.lcmDeckMode === 'static' &&
    ${readiness} === 'PDF preview'`, 'the preview from the first slide did not open with every cell at its value');
  // The process ran, and each cell reached its value once its page loaded, each figure once its scene came.
  // Each figure gives the print its picture once it has drawn at its box: the largest box of its image, the box of the
  // canvas at that moment, holds the picture's pixels. The figure of a fixed size keeps its 300 × 200. The plot takes
  // the height that the card under it leaves, as on the live slide, so its place scales its width and its height alike.
  // The offsets are those of the layout, before the scale of the page.
  // A figure that has drawn paints its whole canvas, its background included. A WebGL canvas that has not drawn gives
  // transparent pixels.
  pdfs.figures = await evaluate(devtools, `[...document.querySelectorAll(
    '#persistent-live-viewport .lcm-live-placeholder img, #a-figure-of-a-fixed-size .lcm-live-placeholder img')]
    .map(image => ({ pixels: [image.naturalWidth, image.naturalHeight].map(size => size / devicePixelRatio),
      drawn: [image.style.maxWidth, image.style.maxHeight].map(parseFloat),
      box: [image.offsetWidth, image.offsetHeight], opaque: (() => {
        const canvas = Object.assign(document.createElement('canvas'),
          { width: image.naturalWidth, height: image.naturalHeight });
        const context = canvas.getContext('2d');
        context.drawImage(image, 0, 0);
        const alpha = context.getImageData(0, 0, canvas.width, canvas.height).data.filter((_, n) => n % 4 === 3);
        return alpha.filter(value => value === 255).length / alpha.length;
      })() }))`);
  const [plotImage, fixedImage] = pdfs.figures;
  const scales = plotImage ? [0, 1].map(n => plotImage.box[n] / plotImage.pixels[n]) : [];
  assert(pdfs.figures.length === 2 &&
    pdfs.figures.every(({ pixels, drawn, opaque }) =>
      [0, 1].every(n => Math.abs(drawn[n] - pixels[n]) <= 1) && opaque >= 0.9) &&
    fixedImage.box.every((size, n) => Math.abs(size - [300, 200][n]) <= 1) &&
    Math.abs(scales[0] - scales[1]) < 0.1 * Math.max(...scales),
    `the preview does not show each figure as it drew at its box: ${JSON.stringify(pdfs.figures)}`);
  // The starter's cell shows its source, and its value, a Bonito app, stands under it. In the preview, that value stands
  // whole under the source, as in the live card.
  await navigate(devtools, `${baseUrl}/presentations/starter/#/a-persistent-live-view`);
  await waitUntil(devtools, `document.documentElement.dataset.lcmDeckReady === 'true' &&
    document.querySelector('section.present iframe')?.dataset.lcmState === 'ready' &&
    !document.querySelector('section.present .lcm-live-loading')`, "the starter's live slide did not show its cell",
  coldStart);
  const starterPreview = previewOpened();
  await menuAction(devtools, 'togglePdfExport');
  await within(starterPreview, coldStart, "the PDF menu did not open the starter's preview");
  await waitUntil(devtools, `document.documentElement?.dataset.lcmDeckMode === 'static' &&
    ${readiness} === 'PDF preview'`, "the starter's preview did not open with its cell at its value");
  pdfs.values = await evaluate(devtools, `[...document.querySelectorAll(
    '.lcm-live-placeholder .sourceCode > output > div:not([hidden])')]
    .map(value => [Math.round(value.offsetHeight), value.scrollHeight])`);
  assert(pdfs.values.length && pdfs.values.every(([height, content]) => height >= content - 1),
    `the preview cuts the value under the source of a cell: ${JSON.stringify(pdfs.values)}`);

  // Once the frames of a deck hold 12 canvases of WGLMakie, a frame of another slide loads on its slide alone. A script
  // that runs before the deck's own gives the first frame that is ready 12 more such canvases, before the deck takes
  // its readiness. The deck then loads no frame of another slide ahead, and a slide loads its frame as it enters.
  const { identifier: capped } = await devtools.command("Page.addScriptToEvaluateOnNewDocument", { source: `
    if (window.top === window) {
      let given = false;
      addEventListener('message', event => {
        if (given || event.data?.type !== 'lcm:child-ready') return;
        given = true;
        const page = event.source.document;
        for (let n = 0; n < 12; n++) {
          const canvas = page.createElement('canvas');
          canvas.dataset.lmSuppressShortcuts = 'true';
          page.body.append(canvas);
        }
      });
    }` });
  await navigate(devtools, deckUrl);
  await devtools.command("Page.removeScriptToEvaluateOnNewDocument", { identifier: capped });
  await waitUntil(devtools, `document.documentElement?.dataset.lcmDeckReady === 'true' &&
    (loaded => loaded.length >= 2 && loaded.every(frame => frame.dataset.lcmState === 'ready'))(
      [...document.querySelectorAll('iframe[data-lcm-src]')].filter(frame => frame.hasAttribute('src')))`,
  'the deck did not load its first frames', coldStart);
  await new Promise(resolve => setTimeout(resolve, 3000));
  const cap = await evaluate(devtools, `[...document.querySelectorAll('iframe[data-lcm-src]')]
    .filter(frame => frame.hasAttribute('src')).map(frame => frame.dataset.lcmSrc)`);
  assert(cap.length === 2 && !cap.includes(await evaluate(devtools, `${probeFrame}.dataset.lcmSrc`)),
    `the deck loaded frames ahead beyond 12 canvases: ${JSON.stringify(cap)}`);
  await evaluate(devtools, `Reveal.slide(Reveal.getIndices(document.querySelector('#a-figure-of-a-fixed-size')).h)`);
  await waitUntil(devtools, `document.querySelector('#a-figure-of-a-fixed-size iframe').dataset.lcmState === 'ready'`,
    'a slide entered beyond 12 canvases did not load its frame', coldStart);

  for (const mode of ["view=print", "print-pdf", "lcm-print", "receiver"]) {
    await navigate(devtools, `${deckUrl}?${mode}`);
    await waitUntil(devtools,
      `document.documentElement?.dataset.lcmDeckMode === 'static'`,
      `${mode} did not select static live mode`);
    const staticResult = await evaluate(devtools, `(() => {
      const frames = Array.from(document.querySelectorAll('.lcm-live-viewport iframe'));
      const placeholders = Array.from(document.querySelectorAll('.lcm-live-placeholder'));
      return {
        frames: frames.length,
        loaded: frames.filter(frame => frame.hasAttribute('src')).length,
        placeholders: placeholders.length,
        visible: placeholders.filter(node => getComputedStyle(node).display !== 'none').length,
      };
    })()`);
    assert(staticResult.frames > 0, `${mode} holds no live frame`);
    assert(staticResult.loaded === 0, `${mode} loaded a live application`);
    assert(staticResult.visible === staticResult.frames, `${mode} did not show every placeholder`);
    assert(await evaluate(devtools, `document.documentElement.dataset.lcmMathNotes === 'static' &&
      !document.querySelector('.lcm-math-callout, .lcm-math-term') &&
      [...document.querySelectorAll('.lcm-math-note')].every(note => note.hidden)`),
      `${mode} installed interactive equation explanations`);
    if (mode !== 'receiver') {
      assert(await evaluate(devtools, `(() => {
        const slides = [...document.querySelectorAll('.slides > section')];
        return !document.querySelector('.pdf-page') &&
          document.documentElement.scrollWidth <= innerWidth &&
          slides.length === 10 && slides.every(slide => {
            const r = slide.getBoundingClientRect();
            return r.left >= 0 && r.right <= innerWidth && r.width > 500 &&
              Math.abs(r.width / r.height - 16 / 9) < 0.01;
          });
      })()`), `${mode} clipped pages in the browser PDF preview`);
      // Each page of the preview shows the number of its slide, within the page.
      const numbers = await evaluate(devtools, `[...document.querySelectorAll('.slides > section')].map(slide => {
        const number = slide.querySelector(':scope > .slide-number');
        const [r, page] = [number?.getBoundingClientRect(), slide.getBoundingClientRect()];
        return number && r.height > 0 && r.top >= page.top && r.bottom <= page.bottom + 0.5 ? number.textContent : '';
      })`);
      assert(numbers.every((number, index) => number === String(index + 1)),
        `the pages of ${mode} do not show the numbers of their slides: ${JSON.stringify(numbers)}`);
      // Nothing in a placeholder of the preview scrolls.
      assert(await evaluate(devtools, `[...document.querySelectorAll('.lcm-live-placeholder, .lcm-live-placeholder *')]
        .every(node => node.scrollHeight <= node.clientHeight + 1 ||
          !['auto', 'scroll'].includes(getComputedStyle(node).overflowY))`), `a placeholder of ${mode} scrolls`);
    }
  }

  // The preview opened by its address, in a tab that keeps no answer, shows the placeholders, and its status says so.
  await evaluate(devtools, `sessionStorage.clear()`);
  await navigate(devtools, `${deckUrl}?lcm-print`);
  await waitUntil(devtools, `document.documentElement.dataset.lcmDeckReady === 'true'`, 'the preview did not open');
  pdfs.address = await evaluate(devtools, readiness);
  assert(pdfs.address === 'PDF preview · 5 of 5 cells shown without their values',
    `the status of the preview opened by its address does not say what its placeholders hold: ${pdfs.address}`);
  await devtools.command("Emulation.setEmulatedMedia", { media: "print" });
  const printStyle = await evaluate(devtools, `(() => {
    const resolveColor = token => {
      const probe = document.createElement('span');
      probe.style.color = 'var(' + token + ')';
      document.body.appendChild(probe);
      const color = getComputedStyle(probe).color;
      probe.remove();
      return color;
    };
    const heading = document.querySelector('.slides > section h2');
    const paragraph = document.querySelector('.slides > section p');
    const reveal = document.querySelector('.reveal');
    const liveSlide = document.querySelector('#persistent-live-viewport');
    const layout = liveSlide.querySelector('.lcm-layout');
    const slot = layout.querySelector('.lcm-slot');
    const frame = slot.querySelector('.lcm-live-viewport');
    const rect = node => {
      const box = node.getBoundingClientRect();
      return { x: box.x, y: box.y, width: box.width, height: box.height };
    };
    return {
      heading: getComputedStyle(heading).color,
      expectedHeading: resolveColor('--lc-heading'),
      text: getComputedStyle(paragraph).color,
      expectedText: resolveColor('--lc-text'),
      background: getComputedStyle(reveal).backgroundColor,
      expectedBackground: (() => {
        const probe = document.createElement('span');
        probe.style.backgroundColor = 'var(--lc-bg)';
        document.body.appendChild(probe);
        const color = getComputedStyle(probe).backgroundColor;
        probe.remove();
        return color;
      })(),
      geometry: {
        slide: rect(liveSlide),
        heading: rect(liveSlide.querySelector('h2')),
        layout: rect(layout),
        slot: rect(slot),
        frame: rect(frame),
        sectionRows: getComputedStyle(liveSlide).gridTemplateRows,
        layoutColumns: getComputedStyle(layout).gridTemplateColumns
      }
    };
  })()`);
  assert(printStyle.heading === printStyle.expectedHeading &&
    printStyle.text === printStyle.expectedText &&
    printStyle.background === printStyle.expectedBackground,
    `print media lost the authored palette: ${JSON.stringify(printStyle)}`);
  assert(printStyle.geometry.heading.height < 100 &&
    printStyle.geometry.layout.y -
      (printStyle.geometry.heading.y + printStyle.geometry.heading.height) < 40,
    `print grid stretched the heading row: ${JSON.stringify(printStyle.geometry)}`);
  assert(printStyle.geometry.frame.width <= printStyle.geometry.slot.width + 1 &&
    printStyle.geometry.frame.height <= printStyle.geometry.slot.height + 1,
    `the live frame escaped its print slot:${JSON.stringify(printStyle.geometry)}`);
  // Clear emulation. Forcing "screen" also forces screen CSS during printToPDF.
  await devtools.command("Emulation.setEmulatedMedia", { media: "" });
  // Browser preview must also fit smaller screens, not only the large audit viewport.
  await setViewport(devtools, 1280, 720);
  assert(await evaluate(devtools, `document.documentElement.scrollWidth <= innerWidth &&
    [...document.querySelectorAll('.slides > section')].every(s =>
      s.getBoundingClientRect().right <= innerWidth && s.getBoundingClientRect().height <= innerHeight - 66)`),
    "PDF preview overflows a 1280px screen");
  await print("address-print.pdf");

  // The PDF menu runs once a cell whose output is empty, however short its run, and then opens the preview. The cell
  // here holds `push!(seen, 1);`, and a run of `seen` in a new session of the deck shows one element.
  const runUntil = async (pattern, message) => {
    for (const deadline = Date.now() + 60_000; ;) {
      await evaluate(devtools, runEcho);
      // The page takes no click before its session connects. The gate clicks every 5 s until the output matches.
      try {
        await waitUntil(devtools, `${echoState}.busy === 'false' && ${pattern}.test(${echoState}.text)`, '', 5_000);
        return;
      } catch (_) { assert(Date.now() < deadline, message); }
    }
  };
  const showEcho = async message => {
    await navigate(devtools, deckUrl);
    await waitUntil(devtools, `document.documentElement.dataset.lcmDeckReady === 'true'`, message);
    await evaluate(devtools, `Reveal.slide(Reveal.getIndices(document.querySelector('#balanced-evidence')).h)`);
    // The page shows the cell's control before Bonito's editor has loaded its script from the network.
    await waitUntil(devtools, `Boolean(${cellDocument}?.querySelector('div.lcm-cell button') &&
      ${cellDocument}.querySelector('.ace_editor')?.env?.editor)`, message, 60_000);
  };
  await showEcho('the echo cell did not show before the PDF menu');
  await evaluate(devtools, `${ace}.setValue('seen = Int[]', 1)`);
  await runUntil('/^Int64\\[\\]/', 'the echo cell did not define seen');
  await evaluate(devtools, `${ace}.setValue('seen;', 1)`);
  await evaluate(devtools, runEcho);
  await waitUntil(devtools, `${echoState}.busy === 'false' && ${echoState}.text === ''`,
    'the echo cell did not empty its output');
  await evaluate(devtools, `${ace}.setValue('push!(seen, 1);', 1)`);
  const emptyPreview = previewOpened();
  await menuAction(devtools, 'togglePdfExport');
  await within(emptyPreview, 60_000, 'the PDF menu did not open the preview after a short run with an empty output');
  await showEcho('the echo cell did not show after the preview');
  await evaluate(devtools, `${ace}.setValue('seen', 1)`);
  await runUntil('/^\\d+-element/', 'the echo cell did not show seen after the preview');
  pdfs.emptyRuns = (await evaluate(devtools, `${echoState}.text`)).trim();
  assert(/^1-element Vector\{Int64\}:\n 1$/.test(pdfs.emptyRuns),
    `the PDF menu did not run the cell with an empty output once: ${JSON.stringify(pdfs.emptyRuns)}`);

  // Ctrl-C ends the server under the open deck. Then the bar does not show a state of Julia or the restart button.
  await navigate(devtools, deckUrl);
  await waitUntil(devtools, `${readiness}.includes('Julia running')`, 'the deck does not show the running process');
  const endedAt = Date.now();
  // In a terminal, Ctrl-C sends SIGINT to the server and to the process of each presentation.
  execSync(`kill -INT ${serverPid} $(pgrep -P ${serverPid})`);
  await waitUntil(devtools, `!${readiness}.includes('Julia') && [...document.querySelectorAll('.lcm-deck-status button')]
    .find(button => button.textContent === 'Restart Julia').hidden`,
    'the deck names a state of Julia, or shows its restart button, 3 s after Ctrl-C', 3_000);
  const serverEnded = { clearedAfter: (Date.now() - endedAt) / 1000 };

  process.stdout.write(`${JSON.stringify({
    audience: audienceReport,
    overview: overviewResult,
    overviewRestored: restoredOverview,
    printLifecycle,
    printStyle,
    pdfs,
    staticModes: ["view=print", "print-pdf", "lcm-print", "receiver"],
    serverEnded
  }, null, 2)}\n`);
} finally {
  devtools.close();
}
