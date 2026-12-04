// Subscribe to the actual Plotly click event on this workspace's mounted charts.
export default function bindPlotClicks({ data, setTriggerValue }) {
    if (!data) return;
    const listeners = new Map();

    function connect() {
        for (const name of data.containers) {
            const scope = Array.from(document.getElementsByClassName(`st-key-${name}`)).at(-1);
            const node = Array.from(scope?.querySelectorAll(".js-plotly-plot") ?? []).at(-1);
            const previous = listeners.get(name);
            if (previous?.node === node) continue;
            if (previous) {
                previous.node.removeListener?.("plotly_click", previous.handler);
                listeners.delete(name);
            }
            if (!node?.on || !node.removeListener) continue;
            const handler = (event) => {
                const point = event.points?.[0];
                if (point?.data?.meta !== data.trace || point.customdata === undefined) return;
                setTriggerValue("clicked", { value: point.customdata, token: data.token });
            };
            node.on("plotly_click", handler);
            listeners.set(name, { node, handler });
        }
    }
    const observer = new MutationObserver(connect);
    observer.observe(document.body, { childList: true, subtree: true });
    connect();
    return () => {
        observer.disconnect();
        for (const { node, handler } of listeners.values()) node.removeListener?.("plotly_click", handler);
    };
}
