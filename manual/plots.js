// Redraws the interactive plots of the manual in the theme of the page (conf.py fills in the colours).
(() => {
    const themes = THEMES;
    const query = window.matchMedia('(prefers-color-scheme: dark)');
    // The example report is a page of its own: it takes the theme that was chosen in the manual
    const standalone = !document.body.dataset.theme;
    const wanted = () => {
        let choice = document.body.dataset.theme;
        if (standalone) try { choice = localStorage.getItem('theme'); } catch { /* storage is blocked */ }
        return choice === 'light' || choice === 'dark' ? choice : (query.matches ? 'dark' : 'light');
    };
    const painter = (from, to) => {
        const colours = Object.fromEntries(Object.keys(to).map(k => [from[k], to[k]]));
        const paint = x => {
            if (typeof x === 'string') return colours[x] || x;
            if (Array.isArray(x)) return x.length && typeof x[0] === 'object' ? x.map(paint) : x;
            if (x && typeof x === 'object' && !ArrayBuffer.isView(x))
                return Object.fromEntries(Object.entries(x).map(([k, v]) => [k, paint(v)]));
            return x;
        };
        return paint;
    };
    let page = 'light';
    const update = () => {
        const theme = wanted(), other = theme === 'dark' ? 'light' : 'dark';
        const paint = painter(themes[other], themes[theme]);
        if (standalone && page !== theme) {
            const style = document.querySelector('style');
            style.textContent = style.textContent.replace(/#[0-9a-f]{6}/g, paint)
                .replace(`color-scheme: ${other}`, `color-scheme: ${theme}`);
            page = theme;
        }
        for (const plot of document.querySelectorAll('.js-plotly-plot'))
            if (plot.layout && plot.layout.paper_bgcolor === themes[other].paper)
                window.Plotly.react(plot, paint(plot.data), paint(plot.layout));
    };
    query.addEventListener('change', update);
    window.addEventListener('storage', update);
    new MutationObserver(update).observe(document.body, {attributes: true, attributeFilter: ['data-theme']});
    if (document.readyState === 'complete') update();
    else window.addEventListener('load', update);
})();
