# LineCableModels.jl Playground

The playground is a Quarto website of presentations. Each presentation is a
folder `presentations/<name>/` with an `index.qmd`, and the landing page,
`index.qmd`, lists them. Reveal supplies the slide controller. The `lcm-deck`
extension in `_extensions/lcm-deck/` sets the layouts and the presentation
controls, and `assets/` holds the palette. `assets/theme.css` holds the colors
of the dark and the light theme and loads the two faces, Lato for text and
JuliaMono for code, from cdnjs, `cdnjs.cloudflare.com`. Without the network,
the pages show the faces of the system.

## Render and serve

The playground uses three kinds of Julia environment. The server runs in
`playground/`. The cells run in `playground/worker/` and in the folder of their
presentation, when that folder has a `Project.toml`. From the folder that holds
`playground/`, these commands install and precompile the packages of each:

```sh
for project in playground playground/worker playground/presentations/*/Project.toml \
    playground/test/fixtures/specimen; do
    julia --project="$project" -e 'using Pkg; Pkg.instantiate()'
done
```

Then, from the same folder:

```sh
julia --project=playground -m Playground
```

The command serves the presentations of `presentations/`. It takes other
folders of presentations as its arguments, and then serves those alone:

```sh
julia --project=playground -m Playground playground/presentations playground/test/fixtures
```

A presentation is a subfolder, with an `index.qmd`, of one of these folders,
and two presentations cannot have the same name. Quarto finds the format
`lcm-deck` only for a document inside the project with `_extensions/lcm-deck/`.
So the command copies the playground's own files and each presentation into one
project, in a temporary folder. It renders that project with the Quarto of
`quarto_jll` and serves `_site`. The process of a presentation runs in the
presentation's own folder.

The site is then at `http://127.0.0.1:8080/`. The options `--host` and
`--port` set the address, and `--no-render` serves the site of the last render.
Every render passes `-M engine:markdown`, which tells Quarto to leave every code
block as text. Ctrl-C ends the server and the process of each presentation.

## Start a presentation

Copy `test/fixtures/starter/` to a new folder of `presentations/`. The
starter is the smallest presentation with a cell. The server lists it only
when its arguments name `test/fixtures/`, as for the specimen. Its front matter
selects the format:

```yaml
format: lcm-deck-revealjs
```

The card of a presentation on the landing page shows the `title`, `subtitle`,
`description` and `image` of its front matter. Quarto takes the description and
the image from the front matter only, and each presentation states both. The
image is a path from the presentation's folder, as `image: cover.svg` for a
file beside its `index.qmd`, and `image-alt` gives the image's text.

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

The specimen, `test/fixtures/specimen/`, shows every layout. The tests serve it
with the presentations of `presentations/`.

## The landing page

The sidebar of the landing page lists the presentations under the headings
that `_quarto.yml` gives in `website.sidebar.contents`:

```yaml
contents:
  - section: Featured
    contents:
      - presentations/non-magnetic-armour/index.qmd
  - section: All presentations
    contents: presentations/*/index.qmd
```

Each entry is the path where the server serves a presentation,
`presentations/<name>/index.qmd`, whatever folder of the server's arguments
contains it, or a pattern of such paths. An entry whose presentation the server
does not serve does not show.

The search field over the list keeps the presentations whose title, subtitle,
description or slide titles contain each word typed, in the sidebar and among
the cards. The sidebar lists, under each, the slides whose titles contain a
word, numbered as the deck numbers them. Ctrl + / moves to the field, and Escape
empties it.

The title of the site, `website.title`, stands under the logo of the sidebar.
The menu of each presentation opens with the same title and the favicon, which
Quarto writes into each page, the title as `og:site_name`.

The card of a presentation with cells shows the state of its Julia process.
**Warm up** starts the process without opening the presentation. While the
process runs the cells and serves the page of each cell once, the card reads
the last line of its log, then **Ready**: from then on, every live view of
the presentation shows without compiling. On each slide the deck's page still
runs the slide's cells once for itself. **Restart** ends the process and warms
it up again. The panel **Julia log** under the cards shows what the process of
each presentation wrote to its error stream since its last start.

## Presenter controls

- The home icon at the bottom right returns to the landing page in the same tab.
- The arrow keys and the space bar move between slides while the focus is outside a form control.
- `S` opens the speaker notes of Reveal.
- `O` turns the overview on and off.
- `F` asks Reveal for full screen.
- `L` turns the red pointer on and off. It is the same red in both themes.
- `E` brings every cell to its value and opens the PDF preview, where **Print / Save PDF** prints the slides and
  **Return to slides** goes back.

The status bar at the bottom reports whether the presentation and the live
frames of the slide have loaded, and whether a resize has ended. In a
presentation with cells, the bar also gives the state of the Julia process, as
in `Ready · Julia running`. The **Restart Julia** button of the bar ends the
process and starts it again. The frames then load as at the open of the
presentation. The overview and the PDF preview hide the button.

Each slide shows its number in the right corner of its lower margin, larger
than the text of the slide. The number stands on the slide in the overview, in
the PDF preview and on each printed page. The status bar also gives it with
the count of slides, as in `3 / 9`.

The pointer leaves the slide where it is. The theme selector chooses between
dark, light and the system's choice. The landing page and every presentation
share the saved choice.

A focused input, select, button or slider keeps its arrow keys. A resize, a
change of orientation, the overview and full screen each start a short
settling state. In the overview, a click on a thumbnail selects that slide, and
`O` or Escape returns to it. The arrow keys move along the overview of Reveal.
The PDF preview is a separate static page. Its return button, `E` and Escape
each reload the presentation at the same slide.

The PDF menu and `E` open the preview once the cells have their values, and
`?view=print` and `?print-pdf` open the same preview by its address. It
scrolls vertically through fitted 16:9 pages, and printing produces one 16:9
page per slide. [Print](#print) describes the content of a PDF.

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
checks the source of each note. The notes join the queue
(`MathJax.Hub.Queue`) of MathJax 2.7.9, which Quarto's Reveal format loads from
jsDelivr, `cdn.jsdelivr.net`.

Quarto adds Popper while `citations-hover` or `footnotes-hover` is on, which is
their default. A presentation that turns both off shows its notes as plain
text.

The overview, the speaker view, the PDF preview and printing show the equation
without the outlines and the explanations. Print shows every incremental item.
A PDF leaves out the text of the explanations, so write on the slide itself
what the audience needs.

Without MathJax or Popper, the footer reports the notes unavailable and the
slide shows the text of each explanation. Without the network, MathJax fails to
load, and each equation shows as its TeX source.

The slide **Balanced evidence** of the specimen has two notes.

## References

A presentation cites with `[@key]` the entries of the file that its front
matter gives as `bibliography:`. The format numbers the citations in the order
of their first appearance, `[1]`. The list of references takes the style of
IEEE from `_extensions/lcm-deck/ieee.csl`. The Citation Style Language
publishes that style under CC BY-SA 3.0, as its file states. A locator that the
style has no label for takes braces: `[@giussani2021, {Eq. 8}]` reads
`[4, Eq. 8]`.

The list stands where the presentation places `::: {#refs}`. Its text has 0.85
of the size of the deck's text, and space separates its entries.
`presentations/non-magnetic-armour/` cites four entries on its last slide.

## Code cells

A cell is a fenced code block of class `lcm-cell` inside a layout slot:

````markdown
::: {.lcm-slot}
```{.julia .lcm-cell autorun="true" echo="false"}
Z = 0.05 + 0.31im;
```
:::
````

The braces start with a dot, so Quarto selects no engine and leaves the block
to `deck.lua`. A cell takes two attributes, each `true` or `false`: `autorun`,
`false` when absent, and `echo`, `true` when absent.

`deck.lua` turns each cell into a live frame that loads `live/cells/<n>`
relative to the page, where `n` counts the cells of the presentation from 1.
The frame's placeholder takes its place in the speaker view, the overview, the
PDF preview and print, where it holds what the cell showed. The frame then lays
out no more. A figure there keeps the canvas that it drew. The placeholder also
shows when the frame's route fails to give a playground page within 15 s, while
the process neither starts nor runs. The status bar then reads `Live view
unavailable`.

The frame of a cell that shows text takes the height of its page. At most, it
takes the height that the panel's other content leaves, and the page folds
beyond it. Frames of values that Bonito renders share the rest of that height.

A WGLMakie figure with `resize_to = :parent` draws at the size of its frame when
its page loads, and draws again at each new size. At a new size, its canvas
takes the size at once, and its text takes its positions 10 to 50 ms later. So
the page of a cell with `echo` false loads once each cell with `echo` true in
its slot shows its card, or turns unavailable. A figure there draws once, at the
height that the cards leave.

The heights of a slide are final once every frame of it is ready. The frame of
a figure shows then, once the figure has drawn at its size without the spinner.
Until then, the frame shows "Loading live view…". A figure of a fixed size,
WGLMakie's default, shows once it has drawn.

From its open, the deck loads the frames of every slide. Those of the slide
shown load at once. The others load in the order of the slides, while fewer
than two of them wait for their page: the worker runs one cell at a time, and
the browser opens six connections to one host. A slide that the audience turns
to before its frames have loaded loads them at once.

Chrome keeps 16 WebGL contexts in the frames of a tab, one for each figure of
WGLMakie, and loses the oldest beyond them: its canvas goes blank. Once the
frames hold 12 figures, the frames of the other slides load on their slide,
and 4 contexts remain for the slide shown. A presentation that shows more than
16 figures loses the first of them.

A slide that does not show lays out, unseen, while a frame of it loads, so that
a figure there draws at its size. Its frames count as loaded once each shows the
page of its cell, not the server's page of a process that starts. Then the slide
lays out no more, and its figures keep what they drew.

The figures of a slide that does not show do not draw until the slide shows:
their page sets their WGLMakie scenes not visible meanwhile. WGLMakie draws a
scene at each animation frame unless the scene is not visible. Chrome holds the
next frame of a figure that it shows until the GPU has drawn the last one. It
does not hold the frames of a figure that it does not show.

A folded page stops at the foot of its frame without a scrollbar. A control
there reads `⌄ 14 more lines`, the lines that the page does not show. A click
on it unfolds the page over the slide, across its width within its margins,
and the control then reads `⌃`. A second click, or a change
of slide, folds the page again. An unfolded page that is taller than the slide
scrolls.

With `echo` true, the placeholder is the cell's highlighted source. With `echo`
false, the source is absent from the page, and the placeholder reads "The value
of this cell shows on the live slide." A cell with `echo` false whose source
ends in `;` has no value to show, so `deck.lua` gives it no frame. It keeps its
entry in `cells.json`, and the other cells keep their numbers. The process runs
it when it starts, so it needs `autorun` true.

The frame shows the page of the cell, which the presentation's process serves.
The frame draws no border or background of its own. With `echo` true, the page
is one card. The card shows the source in an editor, with **Run** in its top
right corner. Under a line, the output shows what the last run gave. Before
the first run, the card contains the source alone.

Run, or Shift+Enter in the editor, evaluates the source of the editor. An edit
changes the source of its tab alone, and another tab or a reload shows the
source of the presentation. With `echo` false, the output and the value fill
the frame without a card. **Run again** shows in their corner under the pointer
and evaluates the source of the presentation.

The source and the output are in JuliaMono, at the size of the code of the
slide. The card takes its colors from the tokens of the theme. The placeholder
of a cell with `echo` true is the same card without Run. It shows while the
frame loads. The live card takes its place in the same box once the editor has
drawn the source and the faces of its text have loaded. `assets/cell.css` draws
the card in both.

The deck loads the regular and the bold face of JuliaMono when it starts, and
shows the placeholders of a slide once both have arrived. Each placeholder
keeps its face from its first frame.

Bonito loads the editor, Ace, from jsDelivr. Without the network, the script of
the editor fails. The card then takes the place of its placeholder without the
editor, and Run evaluates the source of the presentation.

A cell marked `autorun` runs when the process starts, and again for each
browser session that loads its frame. The frame shows the page once that run
ends. Each session has a value of its own, and a reloaded frame runs its cell
again. A cell without a frame runs at the start alone. Any other cell waits for
Run.

The cells of a presentation run one at a time, in `Main` and with the soft scope
of the REPL. The definitions of a cell then hold for every cell that runs after
it, in every tab.

The output of a run is one stream, as the REPL prints it. First comes what the
cell prints to its standard output and its standard error. What it logs with
`@info` or `@warn` stands among those lines, in the order it came. Then comes
the value, as `show` writes it for `text/plain` with the REPL's limits and
colors, at the width of the output. A string shows in quotes.

After a final `;`, and for the value `nothing`, the output does not show a
value. An error shows `ERROR:`, the message that `showerror` gives, and the
frames of the stack down to the cell's own line, muted. The process keeps the
first 1 MiB of the stream. Its colors take the tokens of the theme.

A value that Julia shows as HTML or as an image follows the stream, and
Bonito renders it. A Bonito app, a DOM node and a WGLMakie figure are live:
their controls change them through the process. A value with a LaTeX
form and without an HTML form shows its plain text.

Each run replaces the output. While a cell waits behind another cell or runs,
its control reads **Running** beside a ring that turns. Its last output dims
until the run ends, and the first bytes of the new output replace it. A canvas
of the last value stays in its place until the new value has drawn its canvas.
After an edit and until the next run, the last output dims as well.
The line "Edited since this value" then stands under it, and **Run** takes the
focus color.

A value that holds a canvas clips what passes its place. The page of its frame
does not scroll for it.

Before each run, the page gives the process the width of its output in
columns. When a frame loads, the run of its `autorun` cell comes before the
page, and takes 80 columns. When a cell leaves a task behind, what the task
prints or logs goes to the output of the cell that runs at that moment. Between
runs, it goes to the server's log, after the name of the presentation.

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
- a cell with `echo` false and a final `;` without `autorun` true, which would
  never run

The slide **Balanced evidence** of the specimen has two cells. The first
defines `Z` and has no frame, and the second computes `R` and `L` from it.

## Print

A PDF shows each cell as the audience saw it. A cell with `echo` true prints
its card: the source in its editor, then its output. The output of a cell with
`echo` false takes the place of its frame, without the source.

Every line of a cell prints, and nothing on a page scrolls. A cell taller than
the place of its frame shows at the largest size of text at which it fits that
place. The preview fits it at the size of the window, and a print fits it on the
printed page.

In the output, the text of a run keeps its colors. Bonito apps print as their
markup at the moment of the print, without the behavior of their controls.
Before its first run, a cell with `echo` true prints its source. Any other cell
prints the line "The value of this cell shows on the live slide."

A figure becomes an image of its canvas at the moment of the print. It fills its
place, at most the box that the canvas had. In a panel, the placeholder of a
cell that shows its source takes the height of its content, as its live card
does. Its value stands whole under the source. A figure takes the height that
the card leaves.

When a print begins, the deck sends each frame the message `lcm:print-mode`.
In return, the page of the cell sends `lcm:output` within the dispatch of that
message. This message contains the text of the editor and the output as
markup, with an image in place of each canvas. During the print, the
placeholder of the frame shows that output. After it, the placeholder shows its
source or its line again.

`E` and the PDF menu first bring every cell to its value, and the status bar
counts the cells left. The deck lays every slide out unseen behind the slide
shown, and a figure that draws there takes its size, also at a run of its
cell. The deck waits until each figure has drawn at its size, as it waits
before it shows a frame. A cell with an empty output runs once, as a click on
its control would run it.

The deck then stores the answers in the `sessionStorage` of the tab, under the
name of the presentation. Next it opens the preview, which shows each answer in
its placeholder. When the deck prints, a frame that has not loaded takes the
answer that the tab stores.

The preview opened by its address, in a tab without stored answers, shows the
placeholders alone. Each cell with `echo` true shows its source, and the others
show their line. The status bar gives the number of cells shown without their
values.

A canvas gives its pixels when its context keeps its drawing buffer, as the
contexts of WGLMakie do. Without that buffer, a WebGL canvas prints empty.

## The process of a presentation

The cells of each presentation run in a Julia process of their own. A cell
that fails, or a process that stops, leaves the slides, the landing page and
the other presentations as they are. The process runs `PlaygroundWorker`, the
package in `worker/`, with the presentation's folder as its project when the
folder holds a `Project.toml`, and the worker's own project otherwise. A
presentation's `Project.toml` lists the packages its cells use. When it lists
Bonito, its version, 5.1.1 or later, is the one the worker runs with.

The precompile cache of `PlaygroundWorker` holds the page of a cell and the
serving of that page. A process does not compile them when it starts. Julia
makes that cache once for each set of versions of the worker's dependencies.
The first start of a presentation whose `Project.toml` gives a new set takes
about 12 s longer.

`Playground` starts only when the name of each presentation's folder matches
`^[a-z0-9][a-z0-9-]*$` and does not contain `http`.

The server answers two requests about the processes:

- `GET /api/presentations` gives each presentation the state of its process,
  `stopped`, `starting` or `running`, and its field `starts`. A process is
  `running` once it has run the cells marked autorun and served the page of
  each cell once.
- `POST /api/presentations/<name>/restart` ends the presentation's process and
  starts it again.

The field `starts` counts the starts that began: the first one and each
restart. After a start that failed, the field `error` beside the state gives
the message and the last lines that the process wrote.

The server copies each line that a process writes to its error stream to its
own error stream, after the name of the presentation. It also writes the line to
`_site/presentations/<name>/log.txt`, which contains the lines of the last
start.
The runs of the cells at the start write their output and their time there,
and the worker the time of each page that it serves before it is `running`.

The server passes the HTTP requests and the WebSocket connections under
`/presentations/<name>/live/` to the presentation's process, with that prefix
removed. The slides and their frames then share one origin. The first of these
requests and connections starts the process, and the presentation makes it as
it opens, since its frames load from then on. After the process stopped, only
the restart starts it again.

Until the process listens, and after it stopped, the server answers these
requests with a page that says `Julia starting` or `Julia stopped`. That page
also gives the error of a failed start, and it reloads once the process is
`running`. Once the process listens, the server passes the requests on, also
while it warms up.
A frame loaded in that time then shows its cell. When `starts` grows, the deck
loads the loaded frames of the slide shown again, and its other frames as from
its open.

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

A process ends at once when its input closes, whatever its cells run. The
server closes the input at a restart, and the system closes it when the server
ends. A cell in a loop that does not allocate can block the thread that reads
the input. A restart then kills the process after 1 s, and on Linux the system
kills it when the server ends. So a restart stops a cell that runs too long. The
functions that a cell registers with `atexit` do not run, and the folders that a
cell creates with `mktempdir()` stay.

## The browser gate

`test/browser/run-presentation.sh` checks the starter and the specimen in Chrome, which Node 24
drives through the DevTools protocol. The script also calls `curl`, and
`pdfinfo` and `pdftotext` of Poppler. It starts `Playground` on port 18094, with
`presentations/` and `test/fixtures/`. Then it starts a headless Chrome whose DevTools
listen on port 19334, and `test/browser/presentation_browser.mjs` checks these
points in it.

- The incremental lists of the starter and the specimen, forward, back and in print.
- The landing page, with the state of the process of each presentation that has cells, the search of the
  sidebar, and the warm-up of the starter from its card, until the card reads Ready and the log shows its page.
- The theme saved by an earlier visit, the home link and the Tools menu.
- The frames of the specimen, which its deck loads from its open on the first slide, in the order of the slides, with
  at most two of them waiting for their page and the plot after the card under it. Each slide that does not show lays
  out while its frames load, and no more once they have loaded.
- The figures of the slides that do not show, which do not draw in 1 s on the first slide.
- The title of the first slide, which takes a text selection without a caret, in both themes.
- The card of the `echo` cell at 1280 × 720 and 1920 × 1080, in both themes. Lato and JuliaMono load in the deck
  and in the frames, and no element of a frame has a serif face.
- The source of the card at the size of the code of its slide, and its editor with four lines and no scrollbar.
- The colors of the card, from the tokens of the theme, and its placeholder, in the box of the live card.
- No border around a frame.
- The `echo` cell, with its source alone before the first run, and its frame at the height of its card.
- Shift+Enter in the editor, which runs the cell, and the output in the console's token of each theme.
- An edit, which dims the value and shows the line under it.
- A run of 2 s, during which the control reads `Running`.
- A 100 × 100 matrix, whose lines fit the output at 1280 × 720.
- The page of the matrix, which folds: its output does not scroll, and the control gives the lines it hides.
- A click on the control, which unfolds the page over the slide across its width.
- A second click and a change of slide, which each fold the page.
- The matrix in a print, at the size of text at which the cell fits its place, with nothing that scrolls.
- The plot's cell without a card, its control under the pointer alone, its frame at the slot's free height.
- The plot's slide, which shows its figure as it enters, drawn once at its size, unseen, with no spinner.
- The plot, which draws again once its slide shows.
- The slide of a figure of a fixed size, which shows the figure as it enters, at its 300 px.
- A run again of the plot's cell, whose last canvas stays until the new one has drawn, with no scrollbar on its page.
- The geometry of the six layouts at 1280 × 720, 1920 × 1080, 1280 × 1024, 1366 × 768 and 2560 × 1080.
- The number of each slide in its lower margin, at the same five sizes.
- The equation notes in both themes, by clicks and by keys (`math_notes_browser.mjs`).
- The arrow keys of a focused range control, and `L` outside it.
- The probe's slide, entered while the gate holds back its page from the deck's open: the status bar reads `Loading
  live view…`, and the laser works.
- A frame that keeps its Bonito session across slides and through the overview.
- The plot, which keeps the canvas it drew for its slide through the overview.
- The overview and the PDF preview, opened by real clicks in the menu.
- The probe's page at two display sizes, which does not scroll and shows the status line and the canvas's bottom edge.
- Exact clicks on the canvas probe at two display sizes, and the laser over the frame.
- A change of theme, in the deck and in the frame.
- A cell that runs with the definitions of the cell before it, and the slider that draws the plot again.
- `kill -9` of the specimen's process, and `Julia stopped` in the status bar within 5 s.
- The slides, a math note and the laser, which still work without the process.
- The restart, which leaves one process of the specimen, with a new PID.
- The plot's slide, left while the restarted process starts, which shows its figure as drawn when it enters again.
- The placeholder of the probe, which shows the image of its canvas during a print of the deck, and its line after it.
- The deck opened on its first slide. Its PDF menu counts the cells left down to the probe, whose page the gate
  delays from the deck's open. The preview then opens with every cell at its value, and each figure in the box it
  drew at.
- The deck that `E` returns to, printed while the gate holds back the pages of its cells.
- The preview opened again from the first slide, while the gate delays the scenes of the two figures. Each figure
  shows as it drew at its box, and the figure of a fixed size keeps its 300 × 200.
- The plot in that preview, at the height that its card leaves, and each value under a source, whole.
- The deck whose first frame holds 12 canvases of WGLMakie, which then loads the frames of other slides on their
  slides only, and a slide that loads its frame as it enters.
- The PDF preview, `?view=print`, `?print-pdf` and the speaker view's `?receiver`, with each frame's placeholder in its place.
- The number of each slide on its page in the PDF preview, `?view=print` and `?print-pdf`, and no placeholder that
  scrolls.
- The preview opened by its address in a tab without stored answers, and its status, which counts the cells without their
  values.
- Ctrl-C of the server, which clears the state of Julia and the restart button from the status bar.

Chrome prints three PDFs of nine pages. The first comes from the preview that
the deck opens, and the second from the deck that `E` returns to. In both, the
page of **Balanced evidence** holds the source of the `echo` cell and its value
once each. The page of **Persistent live viewport** holds an image of at least
600 px in width and the label of the slider.

For the third PDF, a tab without stored answers opens the preview by its
address. There the `echo` cell has no value, and the placeholder's line stands
once for each frame of a cell with `echo` false. In every PDF, the first line
of the source of an `echo` cell stands once, and no line of a cell with `echo`
false stands anywhere. The last line of each page contains only the number of
its slide.

From the folder that holds `playground/`:

```sh
playground/test/browser/run-presentation.sh
```

The script exits 0 when every check passes. `LCM_PRESENTATION_TEST_PORT` and
`LCM_PRESENTATION_DEBUG_PORT` set the two ports, and `LCM_BROWSER` names the
browser. The first start of the specimen's process loads WGLMakie, which takes
about a minute.

The script needs `TMPDIR` and stops without it. The server's log, Chrome's
profile and the three PDFs go there. The script removes them when it
ends, with the folder that Chrome makes there for its socket. Chrome stops with
"Socket path too long" when the path of that socket,
`$TMPDIR/com.google.Chrome.XXXXXX/SingletonSocket`, passes 107 characters. A
`TMPDIR` of at most 66 characters works.
