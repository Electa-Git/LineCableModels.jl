(() => {
  'use strict';
  const root = document.documentElement;
  const query = new URLSearchParams(location.search);
  const printView = query.has('lcm-print');
  const receiver = query.has('receiver');
  const staticMode = printView || receiver;
  const frames = [];
  const readyFrames = new WeakSet();
  const connections = new WeakMap();
  const timeouts = new WeakMap();
  let deck, status, readiness, laserButton, restartButton, pageNumber, pointer;
  let settling = false, printing = false, laser = false, overview = false;
  let generation = 0, settleTimer = 0, previousPrintClass = false;
  // The playground's server reports the state of the presentation's Julia process and the number of its starts.
  const presentation = location.pathname.match(/\/presentations\/([^/]+)\//)?.[1];
  let julia = '', starts = Infinity;
  let pointerPosition = { x: innerWidth / 2, y: innerHeight / 2 };
  // The answers of the cells, by the route of each frame. An answer comes from the page of the cell at a print.
  // Otherwise it comes from the storage of this tab, after the last preview of the presentation. `originals` stores the
  // content of each placeholder before its first answer.
  let answers = {};
  try { answers = JSON.parse(sessionStorage.getItem(presentation) ?? '{}'); } catch (_) { /* The tab keeps none. */ }
  const originals = new Map();
  // The number of cells that the deck still brings to their values before it opens the preview.
  let left = 0;
  // The regular and the bold face of the code of the placeholders, once the browser has them.
  let faces = Promise.resolve();

  const slideFrames = slide => slide ? [...slide.querySelectorAll('.lcm-live-viewport iframe')] : [];
  const slotFrames = frame => [...frame.closest('.lcm-slot').querySelectorAll('.lcm-live-viewport iframe')];
  // A frame shows a page of the same origin, whose listeners run within the dispatch of a message. So a page answers
  // before the deck goes on, and at a print before the browser lays out the slides.
  const send = (frame, type, detail = {}) => {
    try {
      frame.contentWindow?.dispatchEvent(new MessageEvent('message', {
        origin: location.origin, source: window, data: { namespace: 'lcm-deck', type, detail } }));
    } catch (_) { /* A failed route can leave the frame on another origin. */ }
  };
  const activeFrames = () => slideFrames(deck?.getCurrentSlide());
  const usable = () => !overview && !printing && !staticMode;

  function updateStatus() {
    if (!status) return;
    const active = activeFrames();
    const failed = active.some(frame => frame.dataset.lcmState === 'unavailable');
    const pending = active.filter(frame => !readyFrames.has(frame)).length;
    const missing = frames.filter(frame => !answers[frame.dataset.lcmSrc]?.html).length;
    readiness.textContent = printView ? 'PDF preview' + (missing ?
      ' · ' + missing + ' of ' + frames.length + ' cells shown without their values' : '') :
      left ? 'Preparing the PDF preview · ' + left + ' of ' + frames.length + ' cells left' :
      receiver ? 'Presenter preview' : overview ? 'Slide overview' :
      !deck?.isReady() ? 'Loading presentation…' : failed ? 'Live view unavailable' :
      pending ? 'Loading live view…' : settling ? 'Resizing…' : 'Ready';
    if (julia) readiness.textContent += ' · Julia ' + julia;
    restartButton.hidden = !julia || !usable();
    const busy = !deck?.isReady() || left > 0 || (usable() && (pending || settling));
    status.dataset.state = failed && usable() ? 'error' : busy ? 'busy' : 'ready';
    laserButton.textContent = 'Laser ' + (laser ? 'on' : 'off') + ' · L';
    laserButton.setAttribute('aria-pressed', String(laser));
    laserButton.disabled = !usable();
    pageNumber.textContent = printView ? (deck?.getTotalSlides() ?? 0) + ' slides' :
      ((deck?.getIndices().h ?? 0) + 1) + ' / ' + (deck?.getTotalSlides() ?? 0);
    root.classList.toggle('lcm-pointer-enabled', laser && usable());
    frames.forEach(frame => {
      try { frame.contentDocument?.documentElement.classList.toggle('lcm-deck-laser', laser && usable()); }
      catch (_) { /* A failed route can leave the frame on another origin. */ }
    });
  }

  function movePointer(x, y) {
    pointerPosition = { x, y };
    if (!pointer) return;
    pointer.style.left = x + 'px';
    pointer.style.top = y + 'px';
  }

  function toggleLaser() {
    if (!usable()) return;
    laser = !laser;
    movePointer(pointerPosition.x, pointerPosition.y);
    updateStatus();
  }

  const editable = target => target?.closest?.(
    'input, select, textarea, button, a[href], [contenteditable="true"], [role="textbox"], [role="slider"], .lcm-math-term, .lcm-math-callout');
  function onKey(event) {
    if (event.ctrlKey || event.metaKey || event.altKey || event.isComposing) return;
    if (editable(event.target)) return;
    const key = event.key.toLowerCase();
    if (key === 'l' || key === 'e' || (printView && key === 'escape')) {
      event.preventDefault();
      event.stopImmediatePropagation();
      if (event.repeat) return;
      if (key === 'l') toggleLaser();
      else togglePdf();
    }
  }

  function syncTheme() {
    const theme = window.LineCableModelsTheme;
    if (!theme) return;
    frames.forEach(frame => send(frame, 'lcm:theme', {
      preference: theme.preference(), resolved: theme.resolved()
    }));
    deck?.getRevealElement().classList.toggle('has-light-background', theme.resolved() === 'light');
    deck?.getRevealElement().classList.toggle('has-dark-background', theme.resolved() === 'dark');
  }

  // A cell's page that shows text gives its frame the height of all its content. In a short frame, the elements that
  // clip or scroll hide a part of that content. The sum adds those parts to the height of the page. The panel shrinks
  // the frame to its free height, where the page folds. A page whose value Bonito renders keeps the free height, and
  // so does any other page. So does a frame behind its placeholder, in the overview, in print and in a static view. A
  // frame of a slide that does not lay out keeps its last height: its slide enters with the heights it had, and a
  // figure there keeps the box it drew at.
  //
  // An unfolded page lies over the slide, across its width within its margins. It starts at the top of its frame, or
  // higher where the slide's lower margin comes first. The viewport then clips it no more. The frame also leaves its
  // grid area, which in a slide would position the frame.
  //
  // In print, the preview, the overview and a static view, the placeholder shows. It takes the largest size of text at
  // which its content fits its place, and every line of its cell shows. A smaller size wraps fewer lines, and the
  // padding keeps its size. The deck halves the interval of sizes ten times, from 0 to 1 em.
  function fit(frame) {
    if (usable() && !frame.getClientRects().length) return;
    let height = 0, unfolded = false;
    try {
      const shell = frame.contentDocument?.querySelector('.lc-widget-shell');
      if (usable() && frame.getClientRects().length && shell?.querySelector('output > div[hidden]')) {
        height = [shell, ...shell.querySelectorAll('div.lcm-cell, output')].reduce(
          (sum, node) => sum + node.scrollHeight - node.clientHeight, shell.getBoundingClientRect().height);
        unfolded = Boolean(shell.querySelector(':scope > button[aria-expanded="true"], ' +
          ':scope > div.lcm-cell > button[aria-expanded="true"]'));
      }
    } catch (_) { /* A failed route can leave the frame on another origin. */ }
    const viewport = frame.parentElement;
    Object.assign(viewport.style, height ?
      { flex: '0 1 auto', height: height + 'px', minHeight: '0', maxHeight: '100%' } :
      { flex: '', height: '', minHeight: '', maxHeight: '' });
    Object.assign(viewport.style, unfolded ?
      { position: 'static', contain: 'none', isolation: 'auto' } : { position: '', contain: '', isolation: '' });
    let over = { position: '', gridArea: '', left: '', top: '', width: '', height: '', zIndex: '' };
    if (unfolded) {
      const slide = viewport.closest('.slides > section');
      const [area, place] = [slide.getBoundingClientRect(), viewport.getBoundingClientRect()];
      const margin = parseFloat(getComputedStyle(slide).paddingBottom);
      const span = Math.min(height, area.height - 2 * margin);
      over = { position: 'absolute', gridArea: 'auto', left: margin + 'px', width: area.width - 2 * margin + 'px',
        top: Math.max(margin, Math.min(place.top - area.top, area.height - margin - span)) + 'px',
        height: span + 'px', zIndex: '3' };
    }
    Object.assign(frame.style, over);
    const placeholder = frame.nextElementSibling;
    placeholder.style.fontSize = '';
    const passes = () => placeholder.firstElementChild?.scrollHeight > placeholder.clientHeight + 1;
    if (usable() || !placeholder.getClientRects().length || !passes()) return;
    const sizes = [0, 1];
    for (let halving = 0; halving < 10; halving++) {
      placeholder.style.fontSize = (sizes[0] + sizes[1]) / 2 + 'em';
      sizes[passes() ? 1 : 0] = parseFloat(placeholder.style.fontSize);
    }
    placeholder.style.fontSize = sizes[0] + 'em';
  }

  function connectFrame(frame) {
    const child = frame.contentWindow;
    fit(frame);
    try {
      if (!child?.document.querySelector('.lc-widget-shell')) return;
      if (connections.get(frame)?.document === child.document) return;
      connections.get(frame)?.abort.abort();
      const abort = new child.AbortController();
      connections.set(frame, { document: child.document, abort });
      // A run changes the output of the page. The frame follows each change of its nodes and of their sizes.
      const resized = new child.ResizeObserver(() => fit(frame));
      const follow = () => {
        child.document.querySelectorAll('.lc-widget-shell, .lc-widget-shell :is(div.lcm-cell, output, output > *)')
          .forEach(node => resized.observe(node));
        fit(frame);
      };
      const changed = new child.MutationObserver(follow);
      changed.observe(child.document.documentElement,
        { subtree: true, childList: true, attributeFilter: ['hidden', 'aria-expanded'] });
      follow();
      abort.signal.addEventListener('abort', () => { resized.disconnect(); changed.disconnect(); });
      child.addEventListener('keydown', onKey, { capture: true, signal: abort.signal });
      child.addEventListener('pointermove', event => {
        const box = frame.getBoundingClientRect();
        movePointer(box.left + event.clientX, box.top + event.clientY);
      }, { passive: true, signal: abort.signal });
      syncTheme();
    } catch (_) { /* A failed route keeps its fallback. */ }
  }

  function acknowledge(frame) {
    // Until the process runs, the server returns a page of its own for the request of a frame. That page holds no
    // output, and it reloads once the process runs. A frame of a slide that does not show waits for the page of its
    // cell, and its slide lays out meanwhile, so that a figure there draws at its size.
    if (!activeFrames().includes(frame) && !frame.contentDocument?.querySelector('.lc-widget-shell output')) return;
    readyFrames.add(frame);
    clearInterval(timeouts.get(frame));
    frame.dataset.lcmState = 'ready';
    frame.parentElement.classList.remove('lcm-live-unavailable');
    // A page that draws a figure shows once its figure has drawn at its final size, which `activate` waits for.
    if (!frame.contentDocument?.querySelector('output canvas[data-lm-suppress-shortcuts]')) {
      frame.parentElement.classList.remove('lcm-live-loading');
    }
    connectFrame(frame);
    send(frame, activeFrames().includes(frame) && !overview ? 'lcm:slide-enter' : 'lcm:slide-leave');
    frames.forEach(load);
    // A frame of the slide shown changes the heights of that slide. `connectFrame` fits a frame of another slide.
    if (activeFrames().includes(frame)) settle('live-ready');
    updateStatus();
  }

  // A card sets the height of its frame once its page is ready. The frame of a cell that hides its source takes the
  // height that the cards of its slot leave. WGLMakie draws a figure at the size of its frame when its page loads. At a
  // later size, its canvas takes the size at once, but its text in pixels moves one poll of WGLMakie later. So the page
  // of a cell that hides its source loads once each card of its slot is ready or unavailable. Its figure then draws
  // once, at its final height.
  const settled = frame => readyFrames.has(frame) || frame.dataset.lcmState === 'unavailable';
  // A figure has drawn when no spinner of WGLMakie turns in its page. Each canvas that WGLMakie resizes then has the box
  // of its parent's parent, which WGLMakie fits with `resize_to = :parent`. WGLMakie draws a figure again at each new
  // box, and its canvas takes that box with the new drawing. It marks its canvases with `data-lm-suppress-shortcuts`,
  // and gives each canvas that it resizes a ResizeObserver. A canvas of a fixed size, WGLMakie's default, keeps the
  // size that it drew at.
  const drawn = frame => {
    try {
      const page = frame.contentDocument;
      const canvases = [...page.querySelectorAll('output canvas[data-lm-suppress-shortcuts]')];
      return !page.querySelector('.wglmakie-spinner') && canvases.every(canvas => {
        if (!canvas.wglmakie_screen?.resizeObserver) return true;
        const [box, place] = [canvas, canvas.parentElement.parentElement].map(node => node.getBoundingClientRect());
        return Math.abs(box.width - place.width) <= 1 && Math.abs(box.height - place.height) <= 1;
      });
    } catch (_) { return true; /* A failed route can leave the frame on another origin. */ }
  };
  const card = frame => Boolean(frame.nextElementSibling.querySelector(
    ':scope > :is(.code-copy-outer-scaffold, div.sourceCode)'));
  const waits = frame => !card(frame) && slotFrames(frame).some(other => card(other) && !settled(other));
  // Every 15 s without its page, the frame turns unavailable unless the server gives the process as 'starting' or
  // 'running'. An unavailable frame shows the placeholder of its cell: its route gave no page of the playground.
  //
  // A frame of the slide shown loads at once. A frame of another slide loads while fewer than two such frames wait for
  // their page. The worker runs one cell at a time and serves the page of a cell once its run has ended. Chrome opens
  // six connections to one host, and the frames of the slide shown and the deck's own requests pass meanwhile.
  //
  // Chrome keeps 16 WebGL contexts in the frames of a tab, one for each canvas of WGLMakie, and loses the oldest
  // beyond them. A frame of another slide also waits once the frames hold 12 such canvases, which leaves 4 to the
  // slide shown. It then loads on its slide.
  function load(frame) {
    if (overview || frame.hasAttribute('src') || frame.dataset.lcmState !== 'loading' || waits(frame)) return;
    const canvases = frames.reduce((sum, other) =>
      sum + (other.contentDocument?.querySelectorAll('canvas[data-lm-suppress-shortcuts]').length ?? 0), 0);
    if (!activeFrames().includes(frame) && (canvases >= 12 || frames.filter(other =>
      !activeFrames().includes(other) && other.hasAttribute('src') && !settled(other)).length >= 2)) return;
    frame.src = frame.dataset.lcmSrc;
    timeouts.set(frame, setInterval(() => {
      if (readyFrames.has(frame) || julia === 'starting' || julia === 'running') return;
      clearInterval(timeouts.get(frame));
      frame.dataset.lcmState = 'unavailable';
      frame.parentElement.classList.remove('lcm-live-loading');
      frame.parentElement.classList.add('lcm-live-unavailable');
      frames.forEach(load);
      updateStatus();
    }, 15000));
  }

  // The deck shows the placeholders of a slide once the faces of their code have arrived. Each placeholder keeps its
  // face from the first frame that shows it.
  const activate = slide => faces.then(() => {
    if (staticMode || overview) return;
    slideFrames(slide).forEach(frame => {
      const route = frame.dataset.lcmSrc;
      if (!frame.dataset.lcmState && route && new URL(route, document.baseURI).origin === location.origin) {
        frame.dataset.lcmState = 'loading';
        frame.parentElement.classList.add('lcm-live-loading');
        const waiting = document.createElement('div');
        waiting.className = 'lcm-live-wait';
        waiting.textContent = 'Loading live view…';
        frame.parentElement.append(waiting);
        frame.addEventListener('load', () => {
          connectFrame(frame);
          send(frame, 'lcm:host-ready');
        });
      }
      load(frame);
    });
    // A figure takes the box of its frame, and a page of text sets the height of its frame once it is ready. So the
    // heights of a slide are final once every frame of it is ready. The frame of a figure shows once every frame of its
    // slide is ready and the figure has drawn. A slide that does not show then lays out no more.
    const shown = () => {
      if (overview) return;
      const loaded = slideFrames(slide).filter(frame => readyFrames.has(frame));
      if (!slideFrames(slide).every(settled) || !loaded.every(drawn)) {
        requestAnimationFrame(shown);
        return;
      }
      slideFrames(slide).forEach(frame => frame.parentElement.classList.remove('lcm-live-loading'));
      updateStatus();
    };
    requestAnimationFrame(shown);
    updateStatus();
  });

  function checkGeometry() {
    if (!usable()) return;
    let invalid = false;
    activeFrames().filter(frame => readyFrames.has(frame)).forEach(frame => {
      for (let node = frame.parentElement; node && node !== root; node = node.parentElement) {
        const transform = getComputedStyle(node).transform;
        if (transform === 'none') continue;
        const matrix = new DOMMatrixReadOnly(transform);
        if (Math.abs(matrix.a - 1) > 0.001 || Math.abs(matrix.d - 1) > 0.001 ||
            Math.abs(matrix.b) > 0.001 || Math.abs(matrix.c) > 0.001) invalid = true;
      }
    });
    status.classList.toggle('lcm-layout-error', invalid);
    if (invalid) readiness.textContent = 'Layout error · reload presentation';
  }

  function settle(reason) {
    clearTimeout(settleTimer);
    const revision = ++generation;
    if (staticMode || printing || overview) return;
    settling = true;
    root.classList.add('lcm-viewport-settling');
    activeFrames().forEach(frame => send(frame, 'lcm:viewport-settling', { reason }));
    updateStatus();
    settleTimer = setTimeout(() => requestAnimationFrame(() => requestAnimationFrame(() => {
      if (revision !== generation || !usable()) return;
      settling = false;
      root.classList.remove('lcm-viewport-settling');
      activeFrames().forEach(fit);
      activeFrames().forEach(frame => send(frame, 'lcm:viewport-settled', {
        width: frame.clientWidth, height: frame.clientHeight, devicePixelRatio
      }));
      updateStatus();
      checkGeometry();
    })), 220);
  }

  function setOverview(active) {
    overview = active;
    root.classList.toggle('lcm-overview-active', active);
    frames.forEach(fit);
    ++generation;
    clearTimeout(settleTimer);
    settling = false;
    root.classList.remove('lcm-viewport-settling');
    activeFrames().forEach(frame => send(frame, active ? 'lcm:slide-leave' : 'lcm:slide-enter'));
    if (!active) { deck.getSlides().forEach(activate); settle('overviewhidden'); }
    updateStatus();
  }

  function enterPrint() {
    if (printing) return;
    if (overview) deck.toggleOverview(false);
    printing = true;
    previousPrintClass = root.classList.contains('print-pdf');
    root.classList.add('lcm-printing', 'print-pdf', 'lcm-static-live');
    frames.forEach(fit);
    // Each placeholder takes the last answer of its cell. The deck first dispatches each stored answer again as an
    // `lcm:output` message. Then the page of each loaded cell sends a new answer within the dispatch of
    // `lcm:print-mode`.
    frames.filter(frame => answers[frame.dataset.lcmSrc]).forEach(frame => window.dispatchEvent(new MessageEvent(
      'message', { origin: location.origin, source: frame.contentWindow, data: {
        namespace: 'lcm-deck', type: 'lcm:output', detail: answers[frame.dataset.lcmSrc] } })));
    frames.forEach(frame => send(frame, 'lcm:print-mode', { active: true }));
    updateStatus();
  }

  function leavePrint() {
    printing = false;
    root.classList.remove('lcm-printing');
    if (!previousPrintClass) root.classList.remove('print-pdf');
    if (!staticMode) root.classList.remove('lcm-static-live');
    // After a print, each placeholder of the deck shows its source or its line again. The preview keeps the values.
    if (!printView) {
      originals.forEach((html, placeholder) => { placeholder.innerHTML = html; });
      originals.clear();
    }
    frames.forEach(fit);
    frames.forEach(frame => send(frame, 'lcm:print-mode', { active: false }));
    settle('afterprint');
    updateStatus();
  }

  async function togglePdf() {
    const url = new URL(location.href);
    url.searchParams.delete('view');
    url.searchParams.delete('print-pdf');
    if (printView) url.searchParams.delete('lcm-print');
    else url.searchParams.set('lcm-print', '');
    if (!staticMode && presentation && frames.length) {
      if (left) return;
      // Before the preview opens, every cell comes to its value. The deck lays every slide out unseen behind the slide
      // shown, and a figure that draws there takes its size, also at a run of its cell. A frame whose process has
      // stopped keeps its placeholder.
      //
      // A cell with an empty output runs once, as a click on its control would run it. The page takes a click only
      // after its script has loaded, and the deck clicks again every 5 s until the run starts. A short run can begin
      // and end between two looks of the deck. An observer of the page's `aria-busy`, set before the first click,
      // records that the run began.
      left = frames.length;
      if (overview) deck.toggleOverview(false);
      deck.getSlides().filter(slide => slide !== deck.getCurrentSlide()).forEach(slide => {
        slide.style.setProperty('display', 'grid', 'important');
        slide.style.visibility = 'hidden';
      });
      deck.getSlides().forEach(activate);
      const clicks = new Map();
      const ran = new WeakSet();
      for (let waiting = frames; waiting.length;) {
        waiting = waiting.filter(frame => {
          if (frame.dataset.lcmState === 'unavailable') return false;
          if (!readyFrames.has(frame)) return true;
          try {
            const shell = frame.contentDocument.querySelector('.lc-widget-shell');
            const output = shell?.querySelector('output');
            // Until its process runs, the frame shows the page of the server, without an output element.
            if (!output) return julia === 'starting' || julia === 'running';
            if (shell.getAttribute('aria-busy') === 'true') ran.add(frame);
            // A figure gives its picture to the print once it has drawn, as its frame shows once it has.
            else if (ran.has(frame) || output.querySelector(':scope > :not([hidden])')) return !drawn(frame);
            else if (Date.now() - (clicks.get(frame) ?? 0) >= 5000) {
              if (!clicks.has(frame)) {
                new MutationObserver((_, observer) => {
                  ran.add(frame);
                  observer.disconnect();
                }).observe(shell, { attributeFilter: ['aria-busy'] });
              }
              shell.querySelector('button').click();
              clicks.set(frame, Date.now());
            }
            return true;
          } catch (_) { return false; /* A failed route can leave the frame on another origin. */ }
        });
        left = waiting.length;
        updateStatus();
        if (left) await new Promise(resolve => setTimeout(resolve, 250));
      }
      // The deck keeps the answers for this tab, by the name of the presentation, and the preview shows them.
      frames.forEach(frame => send(frame, 'lcm:print-mode', { active: true }));
      try { sessionStorage.setItem(presentation, JSON.stringify(answers)); } catch (_) { /* The tab keeps none. */ }
    }
    location.assign(url);
  }

  function playgroundHomeLink() {
    const link = document.createElement('a');
    link.href = '/';
    link.className = 'lcm-deck-home';
    link.dataset.action = 'home';
    link.title = 'Return to playground home';
    link.setAttribute('aria-label', link.title);
    link.innerHTML = '<svg viewBox="0 0 24 24" aria-hidden="true" focusable="false">' +
      '<path d="m3 10 9-7 9 7M5 9v12h14V9M9 21v-8h6v8"/></svg>';
    return link;
  }

  function installStatus() {
    status = document.createElement('footer');
    status.className = 'lcm-deck-status';
    status.setAttribute('aria-label', 'Presentation controls');
    readiness = document.createElement('output');
    readiness.setAttribute('role', 'status');
    readiness.setAttribute('aria-live', 'polite');
    readiness.textContent = 'Loading presentation…';
    status.append(readiness);
    const button = (text, action) => {
      const node = document.createElement('button');
      node.type = 'button'; node.textContent = text;
      node.addEventListener('click', action);
      status.append(node);
      return node;
    };
    restartButton = button('Restart Julia', () => fetch(
      '/api/presentations/' + presentation + '/restart', { method: 'POST' }).catch(() => {}));
    restartButton.hidden = true;
    laserButton = button('Laser off · L', toggleLaser);
    status.append(playgroundHomeLink());
    if (!staticMode) {
      button('Menu', () => deck?.getPlugin('menu')?.toggle()).dataset.action = 'menu';
    }
    button(printView ? 'Return to slides · E' : 'PDF preview · E', togglePdf);
    if (printView) button('Print / Save PDF', () => window.print());
    const label = document.createElement('label');
    label.textContent = 'Theme ';
    const selector = document.createElement('select');
    selector.className = 'lc-control-select';
    selector.dataset.lcmThemeSelector = '';
    selector.setAttribute('aria-label', 'Presentation color theme');
    ['system', 'dark', 'light'].forEach(value => selector.add(new Option(
      value[0].toUpperCase() + value.slice(1), value)));
    selector.value = window.LineCableModelsTheme?.preference() ?? 'dark';
    selector.addEventListener('change', () => window.LineCableModelsTheme.select(selector.value));
    label.append(selector); status.append(label);
    pageNumber = document.createElement('span');
    status.append(pageNumber);
    document.body.append(status);
    pointer = document.createElement('div');
    pointer.className = 'lcm-pointer'; pointer.setAttribute('aria-hidden', 'true');
    document.body.append(pointer);
    movePointer(pointerPosition.x, pointerPosition.y);
  }

  function start() {
    frames.push(...document.querySelectorAll('.lcm-live-viewport iframe[data-lcm-src]'));
    // The browser fetches a face only for text that it lays out, and a placeholder lays out only on its slide. The deck
    // fetches both faces of the code at its start.
    const code = document.querySelector('.lcm-live-placeholder code');
    if (code) {
      const family = getComputedStyle(code).fontFamily;
      faces = Promise.allSettled(['400', '700'].map(weight => document.fonts.load(`${weight} 1em ${family}`)));
    }
    installStatus();
    if (staticMode) root.classList.add('lcm-static-live');
    window.addEventListener('keydown', onKey, true);
    document.addEventListener('pointermove', event => movePointer(event.clientX, event.clientY), { passive: true });
    window.addEventListener('message', event => {
      if (event.origin !== location.origin || event.data?.namespace !== 'lcm-deck') return;
      const frame = frames.find(frame => frame.contentWindow === event.source);
      if (!frame) return;
      if (event.data.type === 'lcm:child-ready') acknowledge(frame);
      if (event.data.type !== 'lcm:output') return;
      // An answer contains what the page of a cell shows. For a cell that shows its source, the placeholder keeps its
      // block and adds the output to it. The block takes the text of the editor when that text differs. For a cell that
      // hides its source, the output replaces the line. An answer without markup leaves the placeholder as it was.
      const answer = event.data.detail;
      const placeholder = frame.nextElementSibling;
      answers[frame.dataset.lcmSrc] = answer;
      if (!originals.has(placeholder)) originals.set(placeholder, placeholder.innerHTML);
      placeholder.innerHTML = originals.get(placeholder);
      const code = placeholder.querySelector('pre.lcm-cell code');
      if (code && 'source' in answer && code.textContent !== answer.source) code.textContent = answer.source;
      if (!answer.html) return;
      if (code) code.closest('div.sourceCode').insertAdjacentHTML('beforeend', answer.html);
      else placeholder.innerHTML = answer.html;
    });
    window.addEventListener('lcm:theme-changed', syncTheme);
    window.addEventListener('beforeprint', enterPrint);
    // A print lays the slides out on pages of 16 in by 9 in, and each placeholder fits its place there. Once the faces
    // of the code have loaded, the deck measures on that layout. The screen then has its own layout again.
    window.addEventListener('beforeprint', () => faces.then(() => {
      const paged = root.classList.contains('lcm-print-view');
      root.classList.add('lcm-print-view');
      root.style.setProperty('--lcm-deck-stage-width', '16in');
      root.style.setProperty('--lcm-deck-stage-height', 'calc(9in - 1px)');
      frames.forEach(fit);
      root.style.removeProperty('--lcm-deck-stage-width');
      root.style.removeProperty('--lcm-deck-stage-height');
      if (!paged) root.classList.remove('lcm-print-view');
    }));
    window.addEventListener('afterprint', leavePrint);
    // A static view lays its slides out anew at each size of the window, and its placeholders fit their places again.
    window.addEventListener('resize', () => { if (staticMode) frames.forEach(fit); }, { passive: true });
    ['resize', 'orientationchange', 'fullscreenchange'].forEach(name =>
      window.addEventListener(name, () => settle(name), { passive: true }));
    const initialize = () => {
      if (!window.Reveal?.isReady()) { setTimeout(initialize, 25); return; }
      deck = window.Reveal;
      deck.registerPlugin('lcm-math-notes', window.LCMMathNotes);
      // A control receives its own keys. The filter acts only where Reveal dispatches a key.
      deck.configure({
        keyboardCondition: event => !editable(event.target),
        scrollActivationWidth: 0,
        autoAnimate: false,
        hideInactiveCursor: false
      });
      root.dataset.lcmDeckMode = staticMode ? 'static' : 'audience';
      const pdf = deck.getPlugin('pdf-export');
      if (pdf) pdf.togglePdfExport = togglePdf;
      deck.addKeyBinding({ keyCode: 76, key: 'L', description: 'Toggle laser pointer' }, toggleLaser);
      deck.addKeyBinding({ keyCode: 69, key: 'E', description: 'PDF preview' }, togglePdf);
      // The Tools menu contains the commands of the presentation. The footer contains the link to the playground.
      // The deck has no scroll mode. The controller removes its menu entry.
      document.querySelector('[onclick*="toggleScrollView"]')?.closest('li')?.remove();
      deck.removeKeyBinding(82);
      // The menu opens with the mark and the name of the site, as the sidebar of the landing page does, and both lead to
      // that page. Quarto writes them into each page from _quarto.yml: the favicon and og:site_name.
      const site = document.querySelector('meta[property="og:site_name"]')?.content;
      const menu = document.querySelector('.slide-menu-wrapper .slide-menu');
      if (site && menu) {
        const home = document.createElement('a');
        home.className = 'lcm-menu-home';
        home.href = '/';
        const mark = document.createElement('img');
        mark.src = document.querySelector('link[rel="icon"]')?.href ?? '';
        mark.alt = '';
        const name = document.createElement('span');
        name.textContent = site;
        home.append(mark, name);
        menu.prepend(home);
      }
      // Each slide contains its number, as each page of Reveal's PDF export does. The slide shows it in the
      // presentation, in the overview, in the preview and in print.
      deck.getSlides().forEach((slide, index) => {
        const number = document.createElement('div');
        number.className = 'slide-number';
        number.textContent = index + 1;
        slide.append(number);
      });
      deck.on('slidechanged', event => {
        // A frame of the slide shown takes the server's page. Once its slide no longer shows, it waits for the page of
        // its cell as a frame of another slide does.
        const waiting = slideFrames(event.previousSlide).filter(frame => readyFrames.has(frame) &&
          frame.contentDocument?.querySelector('.lc-widget-shell') &&
          !frame.contentDocument.querySelector('.lc-widget-shell output'));
        waiting.forEach(frame => {
          readyFrames.delete(frame);
          frame.dataset.lcmState = 'loading';
          frame.parentElement.classList.add('lcm-live-loading');
        });
        if (waiting.length) activate(event.previousSlide);
        slideFrames(event.previousSlide).forEach(frame => send(frame, 'lcm:slide-leave'));
        activate(event.currentSlide);
        if (!overview) slideFrames(event.currentSlide).forEach(frame => send(frame, 'lcm:slide-enter'));
        settle('slidechanged'); updateStatus();
      });
      deck.on('overviewshown', () => setOverview(true));
      deck.on('overviewhidden', () => setOverview(false));
      // The preview is a print on the screen: each placeholder shows what this tab keeps of its cell.
      if (printView) {
        deck.configure({ keyboard: false, overview: false, controls: false, progress: false });
        window.scrollTo(0, 0);
        enterPrint();
        faces.then(() => frames.forEach(fit));
      }
      // From its open, the deck loads the frames of every slide, as `load` describes.
      syncTheme(); deck.getSlides().forEach(activate); settle('ready'); updateStatus();
      const attribution = document.querySelector('.reveal > .footer');
      if (attribution) {
        const label = document.createElement('span');
        label.className = 'lcm-deck-attribution';
        label.textContent = attribution.textContent.trim();
        status.insertBefore(label, laserButton);
      }
      root.dataset.lcmDeckReady = 'true';
    };
    initialize();
    // A new start of the process ends its earlier sessions. Each loaded frame then goes back to no page and loads again,
    // as from the open of the deck.
    if (frames.length && presentation && !staticMode) setInterval(async () => {
      try {
        const answer = (await (await fetch('/api/presentations')).json())[presentation];
        if (answer.starts > starts && deck) {
          frames.filter(frame => frame.hasAttribute('src')).forEach(frame => {
            clearInterval(timeouts.get(frame));
            readyFrames.delete(frame);
            frame.removeAttribute('src');
            frame.dataset.lcmState = 'loading';
            frame.parentElement.classList.remove('lcm-live-unavailable');
            frame.parentElement.classList.add('lcm-live-loading');
          });
          deck.getSlides().forEach(activate);
        }
        starts = answer.starts;
        julia = answer.state;
        updateStatus();
      } catch (_) {
        // Without an answer of the playground's server, the bar does not show a state of Julia or the restart button.
        julia = '';
        updateStatus();
      }
    }, 1000);
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start, { once: true });
  else start();
})();
