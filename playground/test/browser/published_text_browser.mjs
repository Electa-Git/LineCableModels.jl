// The text of a slide can be selected with the mouse and paints no caret, and a field that takes text keeps its caret.
export async function assertPublishedText({ devtools, evaluate, assert }, selector) {
  const sample = await evaluate(devtools, `(() => {
    const heading = document.querySelector(${JSON.stringify(selector)});
    const walker = document.createTreeWalker(heading, NodeFilter.SHOW_TEXT);
    const range = document.createRange();
    range.selectNodeContents(walker.nextNode());
    const box = range.getClientRects()[0];
    return {
      caret: getComputedStyle(heading).caretColor,
      x1: box.left + 2, x2: Math.min(box.right - 2, box.left + 180),
      y: box.top + box.height / 2,
      loaded: [...document.styleSheets].some(sheet => sheet.href?.endsWith('/published-text.css'))
    };
  })()`);
  assert(sample.loaded, "the deck does not load published-text.css");
  assert(sample.caret === "rgba(0, 0, 0, 0)", `${selector} paints a caret`);
  await devtools.command("Input.dispatchMouseEvent", {
    type: "mousePressed", x: sample.x1, y: sample.y, button: "left", buttons: 1, clickCount: 1,
  });
  for (let step = 1; step <= 5; step++) {
    await devtools.command("Input.dispatchMouseEvent", {
      type: "mouseMoved", x: sample.x1 + (sample.x2 - sample.x1) * step / 5,
      y: sample.y, button: "left", buttons: 1,
    });
  }
  await devtools.command("Input.dispatchMouseEvent", {
    type: "mouseReleased", x: sample.x2, y: sample.y, button: "left", buttons: 0, clickCount: 1,
  });
  assert(await evaluate(devtools, "getSelection().toString().trim().length > 0"),
    `dragging the mouse over ${selector} selects no text`);

  // Fields that take text, and the three values of contenteditable that edit, keep their caret. Text that takes
  // none, inside an editor too, paints no caret.
  try {
    await evaluate(devtools, `(() => {
      const fixture = document.createElement('div');
      fixture.id = 'published-text-regression';
      fixture.style.cssText = 'position:fixed;top:10px;left:10px;z-index:10000';
      fixture.innerHTML = '<p>Read-only prose <code>code</code></p>' +
        '<button>Action</button><a href="#">Navigation</a>' +
        '<input aria-label="Test text"><textarea></textarea>' +
        '<input readonly value="Read only"><input disabled>' +
        '<div contenteditable="true"><span>Editor</span>' +
          '<span contenteditable="false">Read only island</span></div>' +
        '<div contenteditable="">Editor</div><div contenteditable="plaintext-only">Editor</div>';
      document.body.append(fixture);
      fixture.querySelector('input').focus();
    })()`);
    const controls = await evaluate(devtools, `(() => {
      const fixture = document.querySelector('#published-text-regression');
      const carets = selector => [...fixture.querySelectorAll(selector)]
        .map(node => getComputedStyle(node).caretColor);
      return {
        reading: carets('p, code, button, a, input[readonly], input[disabled], [contenteditable="false"]'),
        editing: carets('input:not([readonly]):not([disabled]), textarea, [contenteditable]:not([contenteditable="false"])')
      };
    })()`);
    assert(controls.reading.every(value => value === "rgba(0, 0, 0, 0)"),
      "text of the deck that takes no input paints a caret");
    assert(controls.editing.every(value => value !== "rgba(0, 0, 0, 0)"),
      "a field of the deck that takes text lost its caret");
    await devtools.command("Input.insertText", { text: "entry" });
    assert(await evaluate(devtools, "document.querySelector('#published-text-regression input').value === 'entry'"),
      "a field of the deck does not take typed text");
  } finally {
    await evaluate(devtools,
      "document.querySelector('#published-text-regression')?.remove(); getSelection().removeAllRanges()");
  }
}
