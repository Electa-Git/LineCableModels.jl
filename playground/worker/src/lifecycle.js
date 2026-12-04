(() => {
    const accepted = new Set([
        'lcm:slide-enter',
        'lcm:slide-leave',
        'lcm:viewport-settling',
        'lcm:viewport-settled',
        'lcm:print-mode',
        'lcm:host-ready',
        'lcm:theme'
    ]);
    const counts = Object.create(null);
    const root = document.documentElement;
    // The page says it is ready once it shows its cell. Its output is busy until Bonito has run the page's script,
    // which completes the value and sends the deck the output when a print begins. A card shows the cell once Ace has
    // drawn the source and the faces of its text have loaded. The lines take their faces in the layout of the next
    // frame, and Ace measures them again once the faces have loaded. Without the network the script of Ace fails, and
    // the card shows what it has.
    const frame = () => new Promise(resolve => requestAnimationFrame(resolve));
    const failed = new Promise(resolve => window.addEventListener('error', event => {
        if (event.target instanceof HTMLScriptElement) resolve();
    }, true));
    const shown = (async () => {
        if (document.readyState === 'loading') {
            await new Promise(resolve => document.addEventListener('DOMContentLoaded', resolve, { once: true }));
        }
        const output = document.querySelector('.lc-widget-shell output');
        if (output?.getAttribute('aria-busy') === 'true') {
            await Promise.race([failed, new Promise(resolve => {
                const changed = new MutationObserver(() => {
                    if (output.getAttribute('aria-busy') === 'true') return;
                    changed.disconnect();
                    resolve();
                });
                changed.observe(output, { attributeFilter: ['aria-busy'] });
            })]);
        }
        const card = document.querySelector('div.lcm-cell');
        if (!card) return;
        await Promise.race([failed, new Promise(resolve => {
            const drawn = () => card.querySelector('.ace_text-layer .ace_line');
            if (drawn()) return resolve();
            const changed = new MutationObserver(() => {
                if (!drawn()) return;
                changed.disconnect();
                resolve();
            });
            changed.observe(card, { subtree: true, childList: true });
        })]);
        await frame();
        await frame();
        await document.fonts.ready;
        await frame();
        await frame();
    })();
    const ready = () => shown.then(() => window.parent.postMessage({
        namespace: 'lcm-deck', type: 'lcm:child-ready'
    }, window.location.origin));
    // The text of the page takes the size of the code of the slide, which the deck gives the element of the frame.
    const takeCodeSize = () => {
        if (window.frameElement) root.style.fontSize = getComputedStyle(window.frameElement).fontSize;
    };
    takeCodeSize();
    window.addEventListener('lcm:viewport-settled', takeCodeSize);

    window.addEventListener('message', event => {
        if (event.source !== window.parent || event.origin !== window.location.origin) return;
        const message = event.data;
        if (!message || message.namespace !== 'lcm-deck' || !accepted.has(message.type)) return;
        root.classList.add('lcm-deck-embedded');
        if (message.type === 'lcm:host-ready') {
            ready();
            return;
        }
        if (message.type === 'lcm:theme') {
            const detail = message.detail || {};
            if (!['dark', 'light', 'system'].includes(detail.preference) ||
                !['dark', 'light'].includes(detail.resolved)) return;
            root.dataset.lcmTheme = detail.preference;
            root.dataset.lcmResolvedTheme = detail.resolved;
            window.dispatchEvent(new CustomEvent('lcm:theme-changed', { detail }));
            return;
        }
        counts[message.type] = (counts[message.type] || 0) + 1;
        const eventName = message.type.replace(/^lcm:/, '').split('-')
            .map(part => part.charAt(0).toUpperCase() + part.slice(1)).join('');
        root.dataset.lcmDeckEvent = message.type;
        root.dataset.lcmDeckEventCount = String(counts[message.type]);
        root.dataset[`lcmDeck${eventName}Count`] = String(counts[message.type]);
        if (message.type === 'lcm:slide-enter') root.classList.add('lcm-deck-visible');
        if (message.type === 'lcm:slide-leave') root.classList.remove('lcm-deck-visible');
        if (message.type === 'lcm:viewport-settling') root.classList.add('lcm-deck-settling');
        if (message.type === 'lcm:viewport-settled') root.classList.remove('lcm-deck-settling');
        window.dispatchEvent(new CustomEvent(message.type, { detail: message.detail || {} }));
    });

    if (window.parent !== window) ready();
})();
