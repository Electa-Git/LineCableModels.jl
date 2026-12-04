// The landing page shows the state of the Julia process of each presentation that has cells, as the playground's
// server answers it, and what that process writes to its error stream. "Warm up" starts the process without opening
// the presentation. The server gives the process as running once it has served the page of each cell, and the card
// then reads "Ready": each live view of the presentation shows without compiling.
(() => {
  'use strict';
  const cards = new Map([...document.querySelectorAll('article[data-presentation]')]
    .map(card => [card.dataset.presentation, card]));
  const panel = document.querySelector('#julia-log');
  const choice = panel.querySelector('select');
  const dot = panel.querySelector('.lcm-dot');
  const view = panel.querySelector('pre');
  const counts = {};
  const logs = {};
  let states = {};
  let selected = null;

  // A presentation's state on the page: a process that stopped after it started has ended or failed.
  const state = answer => answer.state === 'stopped' && answer.starts > 0 ? 'ended' : answer.state;
  const shownStates = {};
  // The file of the log contains the lines of the last start. Before a start of this server, it can contain those of
  // an earlier server, which the page does not show.
  const fetchLog = async name => {
    if (!states[name]?.starts) {
      logs[name] = '';
      return;
    }
    const answer = await fetch('presentations/' + name + '/log.txt', { cache: 'no-store' });
    logs[name] = answer.ok ? (await answer.text()).replace(/\x1b\[[0-9;]*m/g, '') : '';
  };
  const lastLine = name => (logs[name] ?? '').trimEnd().split('\n').pop().replace(/^\[ (Info|Warning|Error): /, '');

  // The log colors a line as Julia's logger marks it, and a line that continues a message keeps its level.
  const showLog = () => {
    const following = view.scrollTop + view.clientHeight >= view.scrollHeight - 4;
    const text = logs[selected] ?? '';
    view.replaceChildren(...(text ? text.trimEnd().split('\n') : []).reduce((spans, line) => {
      const marked = line.match(/^(?:\[|┌) (Info|Warning|Error):|^(ERROR):/);
      const level = marked ? (marked[1] ?? 'Error').toLowerCase() :
        /^[│└]/.test(line) ? spans.at(-1)?.className ?? '' : '';
      const span = document.createElement('span');
      span.className = level;
      span.textContent = line + '\n';
      spans.push(span);
      return spans;
    }, []));
    if (!text) {
      view.textContent = states[selected]?.starts ? 'The process of ' + selected + ' has written nothing yet.' :
        'Julia has not started for ' + selected + '.';
    }
    if (following) view.scrollTop = view.scrollHeight;
  };
  // The panel shows the log of the presentation chosen in its list, whose options and dot give the state of each
  // process.
  const select = name => {
    selected = name;
    choice.value = name;
    dot.dataset.state = choice.selectedOptions[0]?.dataset.state ?? 'stopped';
    fetchLog(name).then(showLog);
  };
  choice.addEventListener('change', () => select(choice.value));

  const render = name => {
    const answer = states[name];
    const footer = cards.get(name)?.querySelector('footer');
    if (!answer || !footer || !counts[name]) return;
    const shown = state(answer);
    const [output, button] = footer.children;
    footer.hidden = false;
    cards.get(name).dataset.state = shown;
    const word = { starting: 'Julia starting', running: 'Ready', ended: 'Julia stopped' }[shown] ?? 'Julia not started';
    output.textContent = shown === 'starting' ? lastLine(name) || word : word;
    output.title = shown === 'ended' && answer.error ? answer.error : output.textContent;
    button.textContent = shown === 'starting' ? 'Warming up…' : shown === 'running' ? 'Restart' : '▶ Warm up';
    button.disabled = shown === 'starting';
    button.title = shown === 'running' ? 'End the process and warm it up again' :
      'Start Julia, run the cells and serve each live view once, without opening the presentation';
    document.querySelectorAll('#quarto-sidebar [data-presentation="' + name + '"]')
      .forEach(dot => { dot.dataset.state = shown; dot.title = output.textContent; });
    const option = [...choice.options].find(option => option.value === name);
    if (!option) return;
    option.dataset.state = shown;
    if (option.textContent !== name + ' · ' + word) option.textContent = name + ' · ' + word;
    if (name === selected) dot.dataset.state = shown;
  };

  const update = async () => {
    try {
      states = await (await fetch('/api/presentations', { cache: 'no-store' })).json();
    } catch (_) {
      return; // Without the playground's server, the page does not show a state of Julia.
    }
    for (const name of Object.keys(states)) {
      if (!cards.has(name)) continue;
      counts[name] ??= (await (await fetch('presentations/' + name + '/cells.json')).json()).length;
      if (!counts[name]) continue;
      if (![...choice.options].some(option => option.value === name)) {
        choice.add(new Option(name, name));
        panel.hidden = false;
      }
      // The panel reads the log of the process that it shows at each update. The server copies the error stream to
      // the file in a task of its own. It can write the last lines of the warm-up there after the state reads running.
      // The page reads the log of another process while that process warms up, for the last line of its card, and
      // when its state changes.
      const changed = shownStates[name] !== state(states[name]);
      shownStates[name] = state(states[name]);
      if (changed || shownStates[name] === 'starting' || name === selected) {
        const before = logs[name];
        await fetchLog(name);
        if (name === selected && (changed || logs[name] !== before)) showLog();
      }
      render(name);
    }
    if (!selected && choice.options.length) {
      const starting = Object.keys(states).find(name => counts[name] && states[name].state === 'starting');
      select(starting ?? choice.options[0].value);
    }
  };

  cards.forEach((card, name) => card.querySelector('footer button').addEventListener('click', async () => {
    select(name);
    await fetch('/api/presentations/' + name + '/restart', { method: 'POST' }).catch(() => {});
    update();
  }));

  // A dot before each presentation of the sidebar gives the state of its process.
  const entries = [...document.querySelectorAll('#quarto-sidebar .sidebar-section a.sidebar-link')]
    .map(link => [link.getAttribute('href').match(/presentations\/([^/]+)\//)?.[1], link])
    .filter(([name]) => name);
  entries.forEach(([name, link]) => {
    const dot = document.createElement('span');
    dot.className = 'lcm-dot';
    dot.dataset.presentation = name;
    link.prepend(dot);
  });

  // The search field filters the presentations of the sidebar and the cards. It keeps a presentation when each word
  // typed occurs in its title, subtitle, description or slide titles. Under a presentation that it keeps, the sidebar
  // lists the slides whose titles contain a word, numbered as the deck numbers them. Ctrl+/ moves to the field, and
  // Escape empties it.
  const search = document.querySelector('.lcm-search');
  const menu = document.querySelector('#quarto-sidebar .sidebar-menu-container');
  const outlines = {};
  const outline = name => outlines[name] ??= fetch('presentations/' + name + '/index.html')
    .then(answer => answer.text())
    .then(text => [...new DOMParser().parseFromString(text, 'text/html')
      .querySelectorAll('.reveal .slides > section')].map((section, index) => ({
        number: index + 1,
        title: section.querySelector(':scope > h1, :scope > h2')?.textContent.trim() ?? '',
        href: 'presentations/' + name + '/#/' + section.id
      })))
    .catch(() => []);
  let searched = 0;
  const filter = async () => {
    const words = search.value.toLowerCase().split(/\s+/).filter(Boolean);
    const names = [...new Set([...cards.keys(), ...entries.map(([name]) => name)])];
    const run = ++searched;
    const slides = words.length ? await Promise.all(names.map(outline)) : names.map(() => []);
    if (run !== searched) return;
    const found = new Map(names.map((name, n) => {
      const text = [cards.get(name)?.querySelector('a')?.textContent ?? '', ...slides[n].map(slide => slide.title)]
        .join(' ').toLowerCase();
      const matched = slides[n].filter(slide => words.some(word => slide.title.toLowerCase().includes(word)));
      return [name, words.every(word => text.includes(word)) ? matched : null];
    }));
    cards.forEach((card, name) => { card.hidden = found.get(name) === null; });
    entries.forEach(([name, link]) => {
      const item = link.closest('li');
      item.hidden = found.get(name) === null;
      item.querySelector('.lcm-slides')?.remove();
      if (item.hidden || !found.get(name)?.length) return;
      const list = document.createElement('ol');
      list.className = 'lcm-slides';
      found.get(name).forEach(slide => {
        const anchor = document.createElement('a');
        anchor.href = slide.href;
        anchor.dataset.number = slide.number;
        anchor.textContent = anchor.title = slide.title;
        list.append(document.createElement('li'));
        list.lastChild.append(anchor);
      });
      item.append(list);
    });
    document.querySelectorAll('#quarto-sidebar .sidebar-item-section').forEach(section => {
      section.hidden = !section.querySelector('.sidebar-section > .sidebar-item:not([hidden]) a');
    });
    menu.querySelector('.lcm-search-none')?.remove();
    if (words.length && [...found.values()].every(slides => slides === null)) {
      menu.insertAdjacentHTML('beforeend', '<p class="lcm-search-none">No presentation holds these words.</p>');
    }
  };
  search.addEventListener('input', filter);
  search.addEventListener('keydown', event => {
    if (event.key !== 'Escape') return;
    search.value = '';
    filter();
  });
  document.addEventListener('keydown', event => {
    if (!event.ctrlKey || event.key !== '/') return;
    event.preventDefault();
    search.focus();
  });

  document.querySelectorAll('[data-lcm-theme-selector]')
    .forEach(selector => { selector.value = window.LineCableModelsTheme?.preference() ?? 'dark'; });
  update();
  setInterval(update, 1000);
})();
