// A small line chart in SVG, with a crosshair and a tooltip.

const NS = "http://www.w3.org/2000/svg";
const WIDTH = 860, HEIGHT = 340;
const MARGIN = { left: 58, right: 16, top: 24, bottom: 46 };
const X0 = MARGIN.left, X1 = WIDTH - MARGIN.right, Y0 = HEIGHT - MARGIN.bottom, Y1 = MARGIN.top;

function svg(name, attributes, parent, text) {
  const element = document.createElementNS(NS, name);
  for (const [key, value] of Object.entries(attributes)) element.setAttribute(key, value);
  if (text !== undefined) element.textContent = text;
  parent?.append(element);
  return element;
}

// Round tick values, about `count` of them, from min to max.
function ticks(min, max, count) {
  const raw = (max - min) / count, power = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 5, 10].map(m => m * power).find(s => s >= raw * 0.999);
  const result = [];
  for (let i = Math.ceil(min / step - 1e-9); i * step <= max + step * 1e-9; i++) result.push(+(i * step).toPrecision(12));
  return result;
}

export class LineChart {
  // options: label, xTitle, yTitle, formatX(x), formatY(y), formatTick(y)
  constructor(container, options) {
    this.container = container;
    this.options = options;
    this.index = null;
    this.data = null;

    this.svg = svg("svg", { viewBox: `0 0 ${WIDTH} ${HEIGHT}`, role: "img", tabindex: "0", "aria-label": options.label });
    this.tooltip = document.createElement("div");
    this.tooltip.className = "tooltip";
    this.tooltip.hidden = true;
    this.tooltip.setAttribute("aria-live", "polite");
    container.replaceChildren(this.svg, this.tooltip);

    this.svg.addEventListener("pointermove", event => {
      const box = this.svg.getBoundingClientRect();
      this.pointAt((event.clientX - box.left) * WIDTH / box.width);
    });
    this.svg.addEventListener("pointerleave", () => this.hide());
    this.svg.addEventListener("blur", () => this.hide());
    this.svg.addEventListener("keydown", event => this.key(event));
  }

  // data: x: [], series: [{ name, color, y: [] }], yRange: [min, max],
  //       markers: [{ x, label }] (vertical reference lines)
  draw(data) {
    this.data = data;
    const { x, series, yRange: [yMin, yMax], markers = [] } = data;
    const xMin = x[0], xMax = x[x.length - 1];
    this.sx = v => X0 + (v - xMin) / (xMax - xMin) * (X1 - X0);
    this.sy = v => Y0 + (Math.min(Math.max(v, yMin), yMax) - yMin) / (yMax - yMin) * (Y1 - Y0);

    this.svg.replaceChildren();
    for (const v of ticks(yMin, yMax, 6)) {
      const y = this.sy(v);
      svg("line", { class: "grid", x1: X0, x2: X1, y1: y, y2: y }, this.svg);
      svg("text", { class: "tick", x: X0 - 8, y: y + 4, "text-anchor": "end" }, this.svg, this.options.formatTick(v));
    }
    for (const v of ticks(xMin, xMax, 8)) {
      svg("text", { class: "tick", x: this.sx(v), y: Y0 + 18, "text-anchor": "middle" }, this.svg, String(v));
    }
    svg("line", { class: "axis", x1: X0, x2: X1, y1: Y0, y2: Y0 }, this.svg);
    svg("text", { class: "title", x: (X0 + X1) / 2, y: HEIGHT - 6, "text-anchor": "middle" }, this.svg, this.options.xTitle);
    svg("text", { class: "title", x: X0, y: 12 }, this.svg, this.options.yTitle);

    for (const marker of markers) {
      const mx = this.sx(marker.x);
      svg("line", { class: "marker", x1: mx, x2: mx, y1: Y1, y2: Y0 }, this.svg);
      svg("text", { class: "tick", x: mx + 6, y: Y1 + 10 }, this.svg, marker.label);
    }
    for (const s of series) {
      let d = "";
      for (let i = 0; i < x.length; i++) d += `${i ? "L" : "M"}${this.sx(x[i]).toFixed(2)} ${this.sy(s.y[i]).toFixed(2)}`;
      svg("path", { class: "line", d, style: `stroke: ${s.color}` }, this.svg);
    }

    this.hover = svg("g", {}, this.svg);
    if (this.index !== null) this.show(Math.min(this.index, x.length - 1));
  }

  pointAt(position) {
    if (!this.data) return;
    const fraction = (position - X0) / (X1 - X0); // the points are evenly spaced
    const last = this.data.x.length - 1;
    this.show(Math.min(last, Math.max(0, Math.round(fraction * last))));
  }

  key(event) {
    if (!this.data) return;
    if (event.key === "Escape") return this.hide();
    const last = this.data.x.length - 1, step = event.shiftKey ? 1 : Math.max(1, Math.round(last / 100));
    const index = { ArrowLeft: (this.index ?? 0) - step, ArrowRight: (this.index ?? -step) + step, Home: 0, End: last }[event.key];
    if (index === undefined) return;
    event.preventDefault();
    this.show(Math.min(last, Math.max(0, index)));
  }

  show(index) {
    this.index = index;
    const { x, series } = this.data, px = this.sx(x[index]);
    this.hover.replaceChildren();
    svg("line", { class: "crosshair", x1: px, x2: px, y1: Y1, y2: Y0 }, this.hover);

    const heading = document.createElement("div");
    heading.textContent = this.options.formatX(x[index]);
    this.tooltip.replaceChildren(heading);
    for (const s of series) {
      svg("circle", { class: "dot", cx: px, cy: this.sy(s.y[index]), r: 4.5, style: `fill: ${s.color}` }, this.hover);
      const row = document.createElement("div"), key = document.createElement("i"), value = document.createElement("b");
      key.style.background = s.color;
      value.textContent = this.options.formatY(s.y[index]);
      row.append(key, value, ` ${s.name}`);
      this.tooltip.append(row);
    }
    this.tooltip.hidden = false;
    this.tooltip.style.top = `${Y1 / HEIGHT * 100}%`;
    const left = px < (X0 + X1) / 2;
    this.tooltip.style.left = left ? `calc(${px / WIDTH * 100}% + 12px)` : "auto";
    this.tooltip.style.right = left ? "auto" : `calc(${100 - px / WIDTH * 100}% + 12px)`;
  }

  hide() {
    this.index = null;
    this.tooltip.hidden = true;
    this.hover?.replaceChildren();
  }
}
