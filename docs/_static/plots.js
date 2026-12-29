// Shows Plotly plots in the light or dark theme of their page, in reports and in the online manual.
// THEMES is replaced by the colours of pyvpfit.theme.
(() => {
    const themes = {"light": {"paper": "#ffffff", "ink": "#191919", "muted": "#666666", "grid": "#efefef", "data": "#666666", "error": "#b9b9b9", "total": "#257de0", "parts": "#f47230"}, "dark": {"paper": "#191919", "ink": "#efefef", "muted": "#9c9c9c", "grid": "#2e2e2e", "data": "#9c9c9c", "error": "#5c5c5c", "total": "#338ced", "parts": "#e76624"}};
    const query = window.matchMedia('(prefers-color-scheme: dark)');
    const root = document.documentElement, start = root.dataset.start;  // only reports have a start theme
    const known = x => x === 'light' || x === 'dark';
    const stored = () => {
        try { return localStorage.getItem('theme'); } catch { return null; }  // storage may be blocked
    };
    // A report made for one theme starts with it; others use the last choice. The manual sets its own theme.
    let choice = known(start) ? start : stored();
    const paint = (x, colours) => {
        if (typeof x === 'string') return colours[x] || x;
        if (Array.isArray(x)) return x.length && typeof x[0] === 'object' ? x.map(v => paint(v, colours)) : x;
        if (x && typeof x === 'object' && !ArrayBuffer.isView(x))
            return Object.fromEntries(Object.entries(x).map(([k, v]) => [k, paint(v, colours)]));
        return x;
    };
    const update = () => {
        const wish = start ? choice : document.body.dataset.theme;
        const theme = known(wish) ? wish : (query.matches ? 'dark' : 'light');
        const from = themes[theme === 'dark' ? 'light' : 'dark'], to = themes[theme];
        if (start) {
            root.dataset.theme = theme;
            for (const button of document.querySelectorAll('#theme input'))
                button.checked = button.value === (known(wish) ? wish : 'auto');
        }
        const colours = Object.fromEntries(Object.keys(to).map(k => [from[k], to[k]]));
        for (const plot of document.querySelectorAll('.js-plotly-plot'))
            if (plot.layout && plot.layout.paper_bgcolor === from.paper)
                window.Plotly.react(plot, paint(plot.data, colours), paint(plot.layout, colours));
    };
    query.addEventListener('change', update);
    if (start) {
        document.getElementById('theme').addEventListener('change', event => {
            choice = event.target.value;
            if (!known(start)) try { localStorage.setItem('theme', choice); } catch { /* not remembered */ }
            update();
        });
        window.addEventListener('storage', () => {
            if (!known(start)) choice = stored();
            update();
        });
    } else new MutationObserver(update).observe(document.body, {attributes: true, attributeFilter: ['data-theme']});
    if (document.readyState === 'complete') update();
    else window.addEventListener('load', update);
})();
