export default function renderSelector({ parentElement, data, setStateValue }) {
    const label = parentElement.querySelector(".element-label");
    const input = parentElement.querySelector("input");
    const button = parentElement.querySelector("button");
    const list = parentElement.querySelector("ul");
    if (!input || !data) return;

    const { name, id, options } = data;
    let selected = data.selected;
    let active = -1;
    let matches = [];
    const normalize = (value) => value.trim().toLowerCase();

    label.textContent = name;
    label.htmlFor = `${id}-input`;
    input.id = label.htmlFor;
    list.id = `${id}-options`;
    list.setAttribute("aria-label", name);
    input.setAttribute("aria-controls", list.id);

    function close() {
        list.hidden = true;
        input.setAttribute("aria-expanded", "false");
        input.removeAttribute("aria-activedescendant");
        active = -1;
    }

    function revert() {
        input.value = selected;
        close();
    }

    function commit(value) {
        if (!value) {
            revert();
            return;
        }
        const changed = selected !== value;
        selected = value;
        revert();
        if (changed) setStateValue("selected", value);
    }

    function highlight(index) {
        list.children[active]?.setAttribute("aria-selected", "false");
        active = index;
        const item = list.children[active];
        item.setAttribute("aria-selected", "true");
        input.setAttribute("aria-activedescendant", item.id);
        item.scrollIntoView({ block: "nearest" });
    }

    function display(query = "") {
        matches = options.filter((option) => normalize(option).startsWith(query));
        const exact = matches.findIndex((option) => normalize(option) === query);
        if (exact > 0) matches.unshift(...matches.splice(exact, 1));
        list.replaceChildren(...matches.map((option, index) => {
            const item = document.createElement("li");
            item.id = `${list.id}-${index}`;
            item.textContent = option;
            item.setAttribute("role", "option");
            item.setAttribute("aria-selected", "false");
            item.onpointerdown = (event) => event.preventDefault();
            item.onclick = () => commit(option);
            return item;
        }));
        active = -1;
        input.removeAttribute("aria-activedescendant");
        list.hidden = !matches.length;
        input.setAttribute("aria-expanded", String(!list.hidden));
    }

    if (input.dataset.serverValue !== selected || input.value === "") revert();
    input.dataset.serverValue = selected;
    input.onfocus = () => input.select();
    input.onclick = () => {
        if (list.hidden) {
            input.select();
            display();
        }
    };
    input.oninput = () => display(normalize(input.value));
    input.onblur = revert;
    button.onpointerdown = (event) => event.preventDefault();
    button.onclick = () => {
        input.focus();
        if (list.hidden) display();
        else close();
    };
    input.onkeydown = (event) => {
        if (event.isComposing) return;
        const query = normalize(input.value);
        const exact = options.find((option) => normalize(option) === query);
        switch (event.key) {
            case "Tab":
                // Let the browser move to the next or previous focusable control.
                commit(exact);
                break;
            case "Enter":
                event.preventDefault();
                commit(exact || matches[active]);
                break;
            case "Escape":
                event.preventDefault();
                event.stopPropagation();
                revert();
                break;
            case "ArrowDown":
            case "ArrowUp": {
                event.preventDefault();
                const direction = event.key === "ArrowDown" ? 1 : -1;
                if (list.hidden) display(input.value === selected ? "" : query);
                if (matches.length > 0) {
                    const index = active < 0 && direction < 0 ? matches.length - 1 : active + direction;
                    highlight((index + matches.length) % matches.length);
                }
                break;
            }
        }
    };
}
