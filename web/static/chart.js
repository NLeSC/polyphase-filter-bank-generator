// A small line chart in SVG, with a crosshair and a tooltip, and optionally zoom:
// drag a box to zoom in, double-click to see everything again. With the keyboard,
// + and - zoom around the crosshair and 0 shows everything.

const NS = "http://www.w3.org/2000/svg";
const WIDTH = 860, HEIGHT = 340;
const MARGIN = { left: 58, right: 16, top: 24, bottom: 46 };
const X0 = MARGIN.left, X1 = WIDTH - MARGIN.right, Y0 = HEIGHT - MARGIN.bottom, Y1 = MARGIN.top;
const MIN_DRAG = 8;    // a shorter drag is a click
const MIN_POINTS = 16; // zoom in no further than this

const clamp = (v, min, max) => Math.min(Math.max(v, min), max);
let nrCharts = 0;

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
  // options: label, xTitle, yTitle, formatX(x, index), formatY(y, span), formatTick(y), where
  //          span is the height of the visible part; for zoom also: zoom: true,
  //          minYSpan, onZoom(zoomed). With step: true every value is drawn as a
  //          flat piece around its x. With onDrag(x), dragging does not zoom but
  //          reports where the pointer is. x2Title: the name of a second row of
  //          labels under the x-axis, which draw() gets as x2Labels; both names are
  //          then at the left of their rows.
  constructor(container, options) {
    this.container = container;
    this.options = options;
    this.index = null;
    this.data = null;
    this.view = null; // the visible part if zoomed in: { x: [min, max], y: [min, max] }
    this.start = null; // where a drag started
    this.clipId = `clip-${nrCharts++}`;

    this.svg = svg("svg", { viewBox: `0 0 ${WIDTH} ${HEIGHT}`, role: "img", tabindex: "0", "aria-label": options.label });
    this.tooltip = document.createElement("div");
    this.tooltip.className = "tooltip";
    this.tooltip.hidden = true;
    this.tooltip.setAttribute("aria-live", "polite");
    container.replaceChildren(this.svg, this.tooltip);

    this.svg.addEventListener("pointermove", event => {
      const at = this.position(event);
      if (this.start) this.drawBox(at); else this.pointAt(at.x);
    });
    this.svg.addEventListener("pointerleave", () => this.hide());
    if (options.onDrag) {
      this.svg.classList.add("draggable");
      const drag = event => {
        this.hide();
        options.onDrag(this.sx.invert(clamp(this.position(event).x, X0, X1)));
      };
      this.svg.addEventListener("pointerdown", event => {
        if (event.button !== 0 || !this.data) return;
        this.svg.setPointerCapture(event.pointerId);
        this.dragging = true;
        drag(event);
      });
      this.svg.addEventListener("pointermove", event => { if (this.dragging) drag(event); });
      for (const type of ["pointerup", "pointercancel"]) this.svg.addEventListener(type, () => { this.dragging = false; });
    }
    if (options.zoom) {
      this.svg.classList.add("zoomable");
      this.svg.addEventListener("pointerdown", event => {
        if (event.button !== 0 || !this.data) return;
        this.start = this.position(event);
        this.svg.setPointerCapture(event.pointerId);
      });
      this.svg.addEventListener("pointerup", event => {
        const box = this.start && this.dragged(this.position(event));
        this.endDrag();
        if (box) this.zoomTo(box);
      });
      this.svg.addEventListener("pointercancel", () => this.endDrag());
      this.svg.addEventListener("dblclick", () => this.resetZoom());
    }
    this.svg.addEventListener("blur", () => this.hide());
    this.svg.addEventListener("keydown", event => this.key(event));
  }

  // data: x: [], series: [{ name, color, y: [], reference, curve: [] }], yRange: [min, max],
  //       markers: [{ x, label }] (vertical reference lines), x2Labels: [{ x, label }]
  // A reference is a thicker line. With a curve, y are dots and the curve is the line
  // through them: evenly spaced points from the first dot to the last (not with zoom).
  draw(data) {
    this.data = data;
    const { x, series, yRange, markers = [] } = data;
    const full = [x[0], x[x.length - 1]];
    if (this.view && this.view.x[1] > full[1]) this.setView(null); // the new data does not reach that far
    const [xMin, xMax] = this.view?.x ?? full, [yMin, yMax] = this.view?.y ?? yRange;
    this.ySpan = yMax - yMin;
    // The visible points, and one more on each side so that lines run to the edge.
    const last = x.length - 1, scale = last / (full[1] - full[0]);
    this.first = clamp(Math.ceil((xMin - full[0]) * scale - 1e-6), 0, last);
    this.last = clamp(Math.floor((xMax - full[0]) * scale + 1e-6), 0, last);
    const from = Math.max(0, this.first - 1), to = Math.min(last, this.last + 1);

    this.sx = v => X0 + (v - xMin) / (xMax - xMin) * (X1 - X0);
    this.sy = v => Y0 + (v - yMin) / (yMax - yMin) * (Y1 - Y0);

    this.sx.invert = p => xMin + (p - X0) / (X1 - X0) * (xMax - xMin);
    this.sy.invert = p => yMin + (p - Y0) / (Y1 - Y0) * (yMax - yMin);

    this.svg.replaceChildren();
    const clip = svg("clipPath", { id: this.clipId }, this.svg);
    svg("rect", { x: X0, y: Y1, width: X1 - X0, height: Y0 - Y1 }, clip);
    for (const v of ticks(yMin, yMax, 6)) {
      const y = this.sy(v);
      svg("line", { class: "grid", x1: X0, x2: X1, y1: y, y2: y }, this.svg);
      svg("text", { class: "tick", x: X0 - 8, y: y + 4, "text-anchor": "end" }, this.svg, this.options.formatTick(v));
    }
    for (const v of ticks(xMin, xMax, 8)) {
      svg("text", { class: "tick", x: this.sx(v), y: Y0 + 18, "text-anchor": "middle" }, this.svg, String(v));
    }
    if (this.options.x2Title) {
      svg("text", { class: "title", x: 0, y: Y0 + 18 }, this.svg, this.options.xTitle);
      svg("text", { class: "title", x: 0, y: Y0 + 36 }, this.svg, this.options.x2Title);
      for (const { x, label } of data.x2Labels) {
        svg("text", { class: "tick", x: this.sx(x), y: Y0 + 36, "text-anchor": "middle" }, this.svg, label);
      }
    } else {
      svg("text", { class: "title", x: (X0 + X1) / 2, y: HEIGHT - 6, "text-anchor": "middle" }, this.svg, this.options.xTitle);
    }
    svg("line", { class: "axis", x1: X0, x2: X1, y1: Y0, y2: Y0 }, this.svg);
    svg("text", { class: "title", x: X0, y: 12 }, this.svg, this.options.yTitle);

    for (const marker of markers) {
      if (marker.x < xMin || marker.x > xMax) continue;
      const mx = this.sx(marker.x), left = mx > X1 - 130;
      svg("line", { class: "marker", x1: mx, x2: mx, y1: Y1, y2: Y0 }, this.svg);
      svg("text", { class: "tick", x: left ? mx - 6 : mx + 6, y: Y1 + 10, "text-anchor": left ? "end" : "start" }, this.svg, marker.label);
    }
    for (const s of series) {
      let d = "", dots = "";
      const half = this.options.step ? (x[1] - x[0]) / 2 : 0;
      if (s.curve) {
        const spacing = (full[1] - full[0]) / (s.curve.length - 1);
        d = s.curve.map((v, i) => `${i ? "L" : "M"}${this.sx(full[0] + i * spacing).toFixed(2)} ${this.sy(v).toFixed(2)}`).join("");
        dots = x.map((v, i) => `M${this.sx(v).toFixed(2)} ${this.sy(s.y[i]).toFixed(2)}h0`).join(""); // the round ends of lines without length
      } else for (let i = from; i <= to; i++) {
        const y = this.sy(s.y[i]).toFixed(2);
        d += `${i > from ? "L" : "M"}${this.sx(x[i] - half).toFixed(2)} ${y}`;
        if (half) d += `L${this.sx(x[i] + half).toFixed(2)} ${y}`;
      }
      svg("path", { class: s.reference ? "line reference" : "line", d, "clip-path": `url(#${this.clipId})`, style: `stroke: ${s.color}` }, this.svg);
      if (dots) svg("path", { class: s.reference ? "dots reference" : "dots", d: dots, style: `stroke: ${s.color}` }, this.svg);
    }

    this.hover = svg("g", {}, this.svg);
    if (this.index !== null) this.show(this.index);
  }

  pointAt(position) {
    if (!this.data) return;
    const { x } = this.data; // evenly spaced
    this.show(Math.round((this.sx.invert(position) - x[0]) / (x[1] - x[0])));
  }

  // The position of a pointer event in the coordinates of the drawing.
  position(event) {
    const box = this.svg.getBoundingClientRect();
    return { x: (event.clientX - box.left) * WIDTH / box.width, y: (event.clientY - box.top) * HEIGHT / box.height };
  }

  // The box from the start of the drag to `end`, or null if that is only a click.
  // A drag that is almost horizontal keeps the full height, and the other way around.
  dragged(end) {
    const xs = [this.start.x, end.x].map(v => clamp(v, X0, X1)).sort((a, b) => a - b);
    const ys = [this.start.y, end.y].map(v => clamp(v, Y1, Y0)).sort((a, b) => a - b);
    const wide = xs[1] - xs[0] >= MIN_DRAG, high = ys[1] - ys[0] >= MIN_DRAG;
    if (!wide && !high) return null;
    return { x: wide ? xs : [X0, X1], y: high ? ys : [Y1, Y0] };
  }

  drawBox(end) {
    this.hide();
    const box = this.dragged(end);
    if (box) svg("rect", { class: "zoom-box", x: box.x[0], y: box.y[0], width: box.x[1] - box.x[0], height: box.y[1] - box.y[0] }, this.hover);
  }

  endDrag() {
    this.start = null;
    this.hide();
  }

  zoomTo(box) {
    this.zoom(box.x.map(this.sx.invert), box.y.map(this.sy.invert).reverse());
  }

  // Show this part, but not less than the smallest size, and nothing outside the data.
  zoom(xRange, yRange) {
    const { x, yRange: yFull } = this.data;
    const fit = ([min, max], [fullMin, fullMax], minSpan) => {
      const span = clamp(max - min, minSpan, fullMax - fullMin);
      const start = clamp((min + max - span) / 2, fullMin, fullMax - span);
      return [start, start + span];
    };
    const xFull = [x[0], x[x.length - 1]];
    const view = { x: fit(xRange, xFull, MIN_POINTS * (x[1] - x[0])), y: fit(yRange, yFull, this.options.minYSpan) };
    const isFull = ([min, max], [fullMin, fullMax]) => max - min >= (fullMax - fullMin) * (1 - 1e-9);
    this.setView(isFull(view.x, xFull) && isFull(view.y, yFull) ? null : view);
    this.draw(this.data);
  }

  resetZoom() {
    this.setView(null);
    if (this.data) this.draw(this.data);
  }

  setView(view) {
    this.view = view;
    this.options.onZoom?.(view !== null);
  }

  // Zoom horizontally with the keyboard, keeping the crosshair (or else the middle) in place.
  zoomBy(factor) {
    const { x, yRange } = this.data;
    const [min, max] = this.view?.x ?? [x[0], x[x.length - 1]];
    const centre = this.index === null ? (min + max) / 2 : x[this.index];
    this.zoom([centre - (centre - min) * factor, centre + (max - centre) * factor], this.view?.y ?? yRange);
  }

  key(event) {
    if (!this.data) return;
    if (event.key === "Escape") return this.hide();
    if (this.options.zoom && !event.ctrlKey && !event.metaKey && !event.altKey) {
      if (event.key === "+" || event.key === "=") return this.zoomBy(0.5);
      if (event.key === "-") return this.zoomBy(2);
      if (event.key === "0") return this.resetZoom();
    }
    const step = event.shiftKey ? 1 : Math.max(1, Math.round((this.last - this.first) / 100));
    const index = { ArrowLeft: (this.index ?? this.first) - step, ArrowRight: (this.index ?? this.first - step) + step,
                    Home: this.first, End: this.last }[event.key];
    if (index === undefined) return;
    event.preventDefault();
    this.show(index);
  }

  show(index) {
    index = this.index = clamp(index, this.first, this.last);
    const { x, series } = this.data, px = this.sx(x[index]);
    this.hover.replaceChildren();
    svg("line", { class: "crosshair", x1: px, x2: px, y1: Y1, y2: Y0 }, this.hover);

    const heading = document.createElement("div");
    heading.textContent = this.options.formatX(x[index], index);
    this.tooltip.replaceChildren(heading);
    for (const s of series) {
      const py = this.sy(s.y[index]);
      if (py >= Y1 && py <= Y0) svg("circle", { class: "dot", cx: px, cy: py, r: 4.5, style: `fill: ${s.color}` }, this.hover);
      const row = document.createElement("div"), key = document.createElement("i"), value = document.createElement("b");
      key.style.background = s.color;
      value.textContent = this.options.formatY(s.y[index], this.ySpan);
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
