# LineCableModels playground

The playground is a Quarto website of presentations. Each presentation is a
folder `presentations/<name>/` with an `index.qmd`, and the landing page,
`index.qmd`, lists them. Reveal supplies the slide controller. The `lcm-deck`
extension in `_extensions/lcm-deck/` sets the layouts and the presentation
controls, and `assets/` holds the palette.

## Render and serve

From the folder that holds `playground/`:

```sh
julia --project=playground -m Playground
```

The command renders the project with the Quarto of `quarto_jll` and serves
`_site`. The site is then at `http://127.0.0.1:8080/`. The options `--host` and
`--port` set the address, and `--no-render` serves the site of the last render.
Every render passes `-M engine:markdown`, which tells Quarto to leave every code
block as text.

## Start a presentation

Copy `presentations/starter/` to a new folder of `presentations/`. Its front
matter selects the format:

```yaml
format: lcm-deck-revealjs
```

The landing page shows the `title`, `subtitle`, `description` and `image` of
each presentation's front matter. Quarto takes the description and the image
of a presentation from its front matter only, and each presentation states both. The
card of a presentation with cells also shows the state of its Julia process.

Start each slide with a level-two heading, and nest no slide inside another.
Below each heading, put one named layout with the exact number of direct
`.lcm-slot` children that the table gives.

| Layout class | Slots | Geometry |
| --- | ---: | --- |
| `.lcm-layout-full-canvas` | 1 | one region that fills the layout |
| `.lcm-layout-balanced` | 2 | equal columns |
| `.lcm-layout-feature-sidebar` | 2 | dominant region plus sidebar |
| `.lcm-layout-top-split` | 3 | top band over two columns |
| `.lcm-layout-dashboard-grid` | 4 | two-by-two grid |
| `.lcm-layout-media-story` | 2 | media plus narrative |

Add `.lcm-slot-panel` to give a slot the standard panel surface. Write
ordinary Markdown inside slots. Write a compact title inside a panel as
`[Title]{.lcm-panel-title}`. Avoid Markdown headings inside a slot, because
Pandoc can turn them into nested HTML sections.

`presentations/specimen/` shows every layout.

## Presenter controls

- The home icon at the bottom right returns to the landing page in the same tab.
- The arrow keys and the space bar move between slides while the focus is outside a form control.
- `S` opens the speaker notes of Reveal.
- `O` turns the overview on and off.
- `F` asks Reveal for full screen.
- `L` turns the red pointer on and off. It is the same red in both themes.
- `E` opens the PDF preview, where **Print / Save PDF** prints the slides and **Return to slides** goes back.

The status bar at the bottom reports whether the presentation is ready and
whether a resize has ended. The pointer leaves the slide where it is. The
theme selector chooses between dark, light and the system's choice. The
landing page and every presentation share the saved choice.

A focused input, select, button or slider keeps its arrow keys. A resize, a
change of orientation, the overview and full screen each start a short
settling state. In the overview, a click on a thumbnail selects that slide, and
`O` or Escape returns to it. The arrow keys move along the overview of Reveal.
The PDF preview is a separate static page. Its return button reloads the
presentation at the same slide.

The PDF menu, `E`, `?view=print` and `?print-pdf` all open the same preview.
It scrolls vertically through fitted 16:9 pages, and printing produces one
16:9 page per slide.

## Incremental lists

Put Quarto's `.incremental` fenced Div around an ordinary bullet or numbered
list. The items reveal in the order of the source, nested items included, and
a second list follows the first.

The slide **One clear argument** of the starter has a nested bullet list. The
slide **Top band plus two supporting regions** of the specimen has two lists,
nested bullets on the left and numbered steps on the right. Each step forward
reveals one item, and each step back hides it again. A hidden item keeps its
space, and print shows every item.

```markdown
::: {.incremental}
- State the question.
- Show the evidence.
  - Reveal supporting detail next.
- Explain the conclusion.
:::
```

## Equation explanations

Mark an exact term with MathJax's `\cssId`, then give a Markdown block the same
ID. Both belong to the same slide, inside a layout slot:

```markdown
$$
L = \frac{\cssId{impedance-imag}{\Im(Z)}}{\omega}
$$

::: {.lcm-math-note target="impedance-imag"}
**Imaginary part of impedance**

Dividing by angular frequency $\omega$ gives the inductance.
:::
```

An ID is unique across the presentation. It starts with a letter, followed by
letters, digits, hyphens or the character `_`. Write each `\cssId{...}{...}`
literally, never through another TeX macro. A note holds paragraphs, emphasis,
links, lists, code and inline math. `deck.lua` refuses raw HTML, images, nested
notes and Markdown headings in a note. Bold text gives a note its title.

The outlined term responds once MathJax has typeset the equation. The footer
reports the state of the equation notes: they load, they are ready or they are
unavailable. A click
on a term opens its explanation, and a second click closes it. A click on
another term switches to its explanation. A click outside, Escape, the close
button, a change of slide and the overview each close the explanation.

Tab moves the focus between terms. Enter or Space opens the explanation of the
focused term, and Escape returns the focus to the term. A text selection
leaves the term as it is, and so does the pointer.

An explanation takes up none of the slide's space and follows the palette of
the light and the dark theme. Popper, which Quarto bundles, places it within
the slide and moves it on resize. The deck adds the term's outline, the line
to its explanation and the response to clicks and keys. The code of the notes
is `_extensions/lcm-deck/math-notes.js` and `math-notes.css`, and `deck.lua`
checks the source of each note. The notes join the queue of MathJax 2
(`MathJax.Hub.Queue`), the version that Quarto's Reveal format loads.

Quarto adds Popper while `citations-hover` or `footnotes-hover` is on, which is
their default. A presentation that turns both off shows its notes as plain
text.

The overview, the speaker view, the PDF preview and printing show the equation
without the outlines and the explanations. Print shows every incremental item.
A PDF leaves out the text of the explanations, so write on the slide itself
what the audience needs.

Without MathJax or Popper, the footer reports the notes unavailable and the
slide shows the text of each explanation.

The slide **Balanced evidence** of the specimen has two notes.

## Code cells

A cell is a fenced code block of class `lcm-cell` inside a layout slot:

````markdown
::: {.lcm-slot}
```{.julia .lcm-cell autorun="true" echo="false"}
Z = 0.05 + 0.31im
```
:::
````

The braces start with a dot, so Quarto selects no engine and leaves the block
to `deck.lua`. A cell takes two attributes, each `true` or `false`: `autorun`,
`false` when absent, and `echo`, `true` when absent.

`deck.lua` turns each cell into a live frame that loads `live/cells/<n>`
relative to the page, where `n` counts the cells of the presentation from 1.
The cell's highlighted source takes the frame's place in the print view, the
speaker view and the overview. It also shows when the live view is unavailable.
Frames in one panel share the height that the panel's other content leaves.

Beside the rendered page, `deck.lua` writes `cells.json`, one entry per cell in
the order of the source: `index`, `slide`, `source`, `autorun` and `echo`.
`slide` counts the level-two headings from 1. A presentation without cells
gets an empty list.

`deck.lua` refuses the following, with a message that gives the slide:

- a block written `{julia}`, which belongs to the Julia engine of Quarto
- an attribute other than `autorun` and `echo`
- a value other than `true` and `false`
- a cell outside a `.lcm-slot`
- a cell inside a `.lcm-math-note`, which leaves its slide when it opens
- a cell inside the speaker notes, which show in the speaker's window

The slide **Balanced evidence** of the specimen has two cells. The first
defines `Z`, and the second computes `R` and `L` from it.

## The process of a presentation

The cells of each presentation run in a Julia process of their own. A cell
that fails, or a process that stops, leaves the slides, the landing page and
the other presentations as they are. The process runs `PlaygroundWorker`, the
package in `worker/`, with the presentation's folder as its project when the
folder holds a `Project.toml`, and the worker's own project otherwise. A
presentation's `Project.toml` lists the packages its cells use. When it lists
Bonito, its version is the one the worker runs with.

`Playground` starts only when the name of each presentation's folder matches
`^[a-z0-9][a-z0-9-]*$` and does not contain `http`.

The server answers two requests about the processes:

- `GET /api/presentations` gives each presentation the state of its process:
  `stopped`, `starting` or `running`.
- `POST /api/presentations/<name>/restart` ends the presentation's process and
  starts it again.

After a start that failed, the field `error` beside the state gives the message
and the last lines that the process wrote.

The server passes the HTTP requests and the WebSocket connections under
`/presentations/<name>/live/` to the presentation's process, with that prefix
removed. The slides and their frames then share one origin. The first of these
requests and connections starts the process.

The server draws a secret for each process and puts it in the process's
environment variable `PLAYGROUND_SECRET`. The server sends the secret in the
header `Playground-Secret` of all the requests that it passes on. The process
refuses the requests without the secret, so that a page of another site cannot
reach the port where the cells run.

The server answers only the requests whose `Host` is its own address. That is
the value of `--host` with the port and, when that value is `127.0.0.1`,
`localhost` or `::1`, each of the three with the port. Every other `Host` gets
403, and so does a `POST` whose `Origin` is not the server's own. A page of
another site then reaches no cell under a name of its own and restarts no
process. With `--host 0.0.0.0` the server answers nothing: to serve other
machines, `--host` takes this machine's address.

A process ends when the server ends.

## The browser gate

`test/browser/run-presentation.sh` checks the specimen in Chrome, which Node 24
drives through the DevTools protocol. The script renders the project and starts
`Playground` on port 18094. Then it starts a headless Chrome whose DevTools
listen on port 19334, and `test/browser/presentation_browser.mjs` checks these
points in it.

- The incremental lists of the starter and the specimen, forward, back and in print.
- The landing page, with the state of the process of each presentation that has cells.
- The theme saved by an earlier visit, the home link and the Tools menu.
- The geometry of the six layouts at 1280 × 720, 1920 × 1080, 1280 × 1024, 1366 × 768 and 2560 × 1080.
- The equation notes in both themes, by clicks and by keys (`math_notes_browser.mjs`).
- The arrow keys of a focused range control, and `L` outside it.
- A frame that keeps its Bonito session across slides and through the overview.
- The overview and the PDF preview, opened by real clicks in the menu.
- Exact clicks on the canvas probe at two display sizes, and the laser over the frame.
- A change of theme, in the deck and in the frame.
- A cell that runs with the definitions of the cell before it, and the slider that draws the plot again.
- `kill -9` of the specimen's process, the slides that still turn, and the restart.
- The PDF preview, `?view=print`, `?print-pdf` and the speaker view's `?receiver`, with each cell's source in place of its frame.

Chrome prints two PDFs, one of the slides and one of the PDF preview. Each
has nine pages and, in place of each cell's frame, the first line of the
cell's source.

From the folder that holds `playground/`:

```sh
playground/test/browser/run-presentation.sh
```

The script exits 0 when every check passes. `LCM_PRESENTATION_TEST_PORT` and
`LCM_PRESENTATION_DEBUG_PORT` set the two ports, and `LCM_BROWSER` names the
browser. The temporary files go under `TMPDIR`. Chrome puts its socket there
too, and a long `TMPDIR` makes it fail with "Socket path too long". The first
start of the specimen's process loads WGLMakie, which takes about a minute.
