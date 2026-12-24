import { getFilter, getChannelized, getReconstructed } from "./api.js";
import { LineChart } from "./chart.js";

const MAX_COEFFICIENTS = 16384; // the same limits as in server.cc
const MAX_RECONSTRUCT_COEFFICIENTS = 1024;
const COLORS = { Hamming: "var(--series-1)", Blackman: "var(--series-2)", Gaussian: "var(--series-3)", Kaiser: "var(--series-4)",
                 "Plain FFT": "var(--series-5)", Original: "var(--text)" };

const $ = id => document.getElementById(id);
const channelsInput = $("channels"), tapsInput = $("taps");
const frequencyInput = $("frequency"), frequencyInput2 = $("frequency2"), fftInput = $("fft");
const windowInputs = [...document.querySelectorAll("input[name=window]")];
const tabs = [...document.querySelectorAll("[role=tab]")];
const dB = value => `${value.toFixed(1)} dB`;
// Below -140 dB it is only rounding noise. Adding 0 turns -0 into 0.
const power = value => value < -140 ? "below -140 dB" : dB(Math.round(value * 10) / 10 + 0);

const responseChart = new LineChart($("response"), {
  label: "Frequency response of the prototype filter. Use the arrow keys to read values, plus and minus to zoom, and 0 to reset the zoom.",
  xTitle: "Distance from the channel centre (channel widths)", yTitle: "Gain (dB)",
  formatX: x => `${x.toFixed(3)} channel widths`, formatTick: String,
  formatY: (y, span) => `${y.toFixed(span < 1 ? 4 : span < 20 ? 2 : 1)} dB`,
  zoom: true, minYSpan: 0.01, onZoom: zoomed => { $("reset-zoom").disabled = !zoomed; },
});
const coefficientChart = new LineChart($("coefficients"), {
  label: "Coefficients of the prototype filter. Use the arrow keys to read values.",
  xTitle: "Coefficient number", yTitle: "Coefficient",
  formatX: x => `n = ${x}`, formatY: y => y.toPrecision(4), formatTick: String,
});

const channelChart = new LineChart($("channelized"), {
  label: "Power in each channel. Use the arrow keys to read values, and the slider above to move the signal.",
  xTitle: "Frequency", yTitle: "Power (dB)",
  formatX: (x, k) => `channel ${k % channelized.channels}`, formatY: power, formatTick: String,
  x2Title: "Channel", step: true, onDrag: moveSignal,
});
const errorChart = new LineChart($("error-chart"), {
  label: "Error of the combined signal, by its frequency. Use the arrow keys to read values, and the slider above to move the signal.",
  xTitle: "Frequency", yTitle: "Error (dB)", x2Title: "Channel",
  formatX: x => `frequency ${x.toFixed(4)}`, formatY: power, formatTick: String, onDrag: moveSignal,
});
const signalChart = new LineChart($("signal-chart"), {
  label: "The original signal and the combined signal. Use the arrow keys to read values.",
  xTitle: "Time (samples)", yTitle: "Signal",
  formatX: x => `sample ${x}`, formatY: y => y.toFixed(3), formatTick: String,
});

let filter = null, channelized = null, reconstructed = null; // the last replies of the server

function fillTable(table, head, rows) {
  const line = (cells, tag) => {
    const tr = document.createElement("tr");
    for (const text of cells) {
      const cell = document.createElement(tag);
      cell.textContent = text;
      tr.append(cell);
    }
    return tr;
  };
  table.replaceChildren(line(head, "th"), ...rows.map(row => line(row, "td")));
}

function draw() {
  if (!filter) return;
  const { channels, pointsPerChannel } = filter;
  const chosen = new Set(windowInputs.filter(input => input.checked).map(input => input.value));
  const windows = filter.windows.filter(w => chosen.has(w.name));

  const x = filter.windows[0].response.map((_, i) => i / pointsPerChannel);
  responseChart.draw({
    x, yRange: [-140, 10],
    series: windows.map(w => ({ name: w.name, color: COLORS[w.name], y: w.response })),
    markers: [{ x: 0.5, label: "channel edge" }, { x: 1, label: "next channel centre" }],
  });

  // The filter is smooth, so for the plot some 2000 points are plenty.
  const length = filter.windows[0].coefficients.length, stride = Math.ceil(length / 2000);
  const positions = [];
  for (let n = 0; n < length; n += stride) positions.push(n);
  const all = filter.windows.flatMap(w => w.coefficients); // all windows, so the axis stays put
  const min = all.reduce((a, b) => Math.min(a, b)), max = all.reduce((a, b) => Math.max(a, b));
  coefficientChart.draw({
    x: positions, yRange: [min * 1.1, max * 1.05],
    series: windows.map(w => ({ name: w.name, color: COLORS[w.name], y: positions.map(n => w.coefficients[n]) })),
  });

  fillTable($("summary"), ["Window", "At the channel edge", "At the next channel centre", "Worst case beyond that"],
    filter.windows.map(w => [w.name, dB(w.edge), dB(w.nextCentre), dB(w.worstBeyond)]));

  const names = windows.map(w => w.name);
  const eighth = pointsPerChannel / 8;
  fillTable($("response-table"), ["Channel widths", ...names],
    x.flatMap((v, i) => i % eighth ? [] : [[v.toFixed(3), ...windows.map(w => dB(w.response[i]))]]));
  const step = Math.max(1, Math.floor(length / 64));
  fillTable($("coefficient-table"), ["n", ...names],
    Array.from({ length: Math.ceil(length / step) }, (_, i) => [i * step, ...windows.map(w => w.coefficients[i * step].toPrecision(6))]));
}

// Number every channel, or if there are too many every 2nd, 4th, and so on.
function channelLabels(channels) {
  let step = 1;
  while (channels / step > (channels > 100 ? 16 : 32)) step *= 2;
  const labels = [];
  for (let i = 0; i <= channels; i += step) labels.push({ x: i / channels - 0.5, label: i % channels });
  return labels;
}

function drawChannels() {
  if (!channelized) return;
  const { channels, frequency, banks } = channelized;
  const chosen = new Set(windowInputs.filter(input => input.checked).map(input => input.value));
  if (fftInput.checked) chosen.add("Plain FFT");
  const shown = banks.filter(bank => chosen.has(bank.name));

  // Channel 0 is centred at -0.5, which is the same frequency as 0.5: one half
  // of it is at each end of the band. So it is drawn twice.
  const around = [...banks[0].power.keys(), 0];
  channelChart.draw({
    x: around.map((_, i) => i / channels - 0.5), yRange: [-140, 10],
    series: shown.map(bank => ({ name: bank.name, color: COLORS[bank.name], y: around.map(k => bank.power[k]) })),
    markers: [{ x: frequency, label: "signal" }],
    x2Labels: channelLabels(channels),
  });

  const position = (frequency + 0.5) * channels, nearest = Math.round(position), offset = position - nearest;
  const wrap = k => (k + channels) % channels, own = wrap(nearest);
  const next = wrap(nearest + (offset < 0 ? -1 : 1)), other = wrap(nearest + (offset < 0 ? 1 : -1));
  $("signal-channel").textContent = `Channel ${own}, ${Math.abs(offset).toFixed(2)} channel widths from its centre`;
  fillTable($("channel-summary"), ["", "In its own channel", "In the nearest other channel", "Worst of the rest"],
    banks.map(bank => [bank.name, power(bank.power[own]), power(bank.power[next]),
      power(bank.power.reduce((worst, p, k) => [own, next, other].includes(k) ? worst : Math.max(worst, p), -Infinity))]));
  fillTable($("channel-table"), ["Channel", ...shown.map(bank => bank.name)],
    banks[0].power.map((_, k) => [k, ...shown.map(bank => power(bank.power[k]))]));
}

function drawReconstructed() {
  if (!reconstructed) return;
  const { channels, frequency, original, originalCurve, banks } = reconstructed;
  const sampling = document.querySelector("input[name=sampling]:checked").value;

  // The errors run from a channel centre to its edge. They are the same on the
  // other side and in every channel, so repeat them over the whole band.
  const half = 32, points = Array.from({ length: 2 * half * channels + 1 }, (_, i) => i);
  const distance = i => Math.abs((i + half) % (2 * half) - half);
  errorChart.draw({
    x: points.map(i => i / (2 * half * channels) - 0.5), yRange: [-140, 10],
    series: banks.map(bank => ({ name: bank.name, color: COLORS[bank.name], y: points.map(i => bank[sampling].errors[distance(i)]) })),
    markers: [{ x: frequency, label: "signal" }], x2Labels: channelLabels(channels),
  });
  signalChart.draw({
    x: Array.from({ length: 64 }, (_, i) => i), yRange: [-2, 2],
    series: [...(original.length ? [{ name: "Original", color: COLORS.Original, y: original, curve: originalCurve, reference: true }] : []),
      ...banks.map(bank => ({ name: bank.name, color: COLORS[bank.name], y: bank[sampling].signal, curve: bank[sampling].curve }))],
  });
  fillTable($("error-summary"), ["Error for this signal", "Critically sampled", "2x oversampled"],
    banks.map(bank => [bank.name, power(bank.critical.error), power(bank.oversampled.error)]));
  fillTable($("signal-table"), ["Sample", "Original", ...banks.map(bank => bank.name)],
    original.map((v, i) => [i, v.toFixed(4), ...banks.map(bank => bank[sampling].signal[i].toFixed(4))]));
  fillTable($("error-table"), ["Channel widths from the centre", ...banks.map(bank => bank.name)],
    Array.from({ length: half + 1 }, (_, i) => [(i / (2 * half)).toFixed(3), ...banks.map(bank => power(bank[sampling].errors[i]))]));
}

function changeWindows() {
  draw();
  drawChannels();
  updateReconstructed();
}

const messages = new Map(); // the error message of each task, if any

// Makes a function that runs the task, one at a time. If it is called while the
// task runs, the task runs once more after that, with the latest settings.
function latest(task) {
  let busy = false, changed = false;
  return async () => {
    changed = true;
    if (busy) return;
    busy = true;
    while (changed) {
      changed = false;
      let message = "";
      try {
        await task();
      } catch (error) {
        message = `Cannot get the data (${error.message.trim()}). Is the server still running?`;
      }
      messages.set(task, message);
      const shown = [...messages.values()].find(m => m) ?? "";
      $("error").textContent = shown;
      $("error").hidden = !shown;
      document.body.classList.toggle("stale", shown !== "");
    }
    busy = false;
  };
}

const updateFilter = latest(async () => {
  filter = await getFilter(channelsInput.value, tapsInput.value);
  draw();
});

const updateChannels = latest(async () => {
  channelized = await getChannelized(channelsInput.value, tapsInput.value, frequencyInput.value);
  drawChannels();
});

const updateReconstructed = latest(async () => {
  const possible = channelsInput.value * tapsInput.value <= MAX_RECONSTRUCT_COEFFICIENTS;
  $("too-large").hidden = possible;
  $("reconstruction").hidden = !possible;
  if (!possible) return;
  reconstructed = await getReconstructed(channelsInput.value, tapsInput.value, frequencyInput.value,
    windowInputs.filter(input => input.checked).map(input => input.value));
  drawReconstructed();
});

function update() {
  const channels = +channelsInput.value;
  tapsInput.max = Math.min(64, MAX_COEFFICIENTS / channels); // lowers the value too, if needed
  $("taps-value").textContent = tapsInput.value;
  $("size").textContent = `${(channels * tapsInput.value).toLocaleString("en")} coefficients`;
  updateFilter();
  updateChannels();
  updateReconstructed();
}

function showFrequency(frequency) {
  frequencyInput.value = frequency; // rounds it
  frequencyInput2.value = frequencyInput.value;
  for (const id of ["frequency-value", "frequency2-value"]) $(id).textContent = (+frequencyInput.value).toFixed(3);
}

function moveSignal(frequency) {
  showFrequency(frequency);
  updateChannels();
  updateReconstructed();
}

function showTab(tab) {
  for (const t of tabs) {
    t.setAttribute("aria-selected", t === tab);
    t.tabIndex = t === tab ? 0 : -1;
    $(t.getAttribute("aria-controls")).hidden = t !== tab;
  }
}

// The address remembers the tab, for when the page is loaded again.
function chooseTab(tab) {
  showTab(tab);
  history.replaceState(null, "", tab === tabs[0] ? location.pathname : "#inverse");
}

function download() {
  if (!filter) return;
  const lines = [["n", ...filter.windows.map(w => w.name)].join(",")];
  filter.windows[0].coefficients.forEach((_, n) => lines.push([n, ...filter.windows.map(w => w.coefficients[n])].join(",")));
  const link = document.createElement("a");
  link.href = URL.createObjectURL(new Blob([lines.join("\n") + "\n"], { type: "text/csv" }));
  link.download = `filter-${filter.channels}x${filter.taps}.csv`;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 1000);
}

channelsInput.addEventListener("input", update);
tapsInput.addEventListener("input", update);
for (const input of windowInputs) input.addEventListener("input", changeWindows);
fftInput.addEventListener("input", drawChannels);
for (const input of [frequencyInput, frequencyInput2]) input.addEventListener("input", () => moveSignal(input.value));
for (const input of document.querySelectorAll("input[name=sampling]")) input.addEventListener("input", drawReconstructed);
for (const [i, tab] of tabs.entries()) {
  tab.addEventListener("click", () => chooseTab(tab));
  tab.addEventListener("keydown", event => {
    if (event.key !== "ArrowLeft" && event.key !== "ArrowRight") return;
    const other = tabs[1 - i]; // there are two
    chooseTab(other);
    other.focus();
  });
}
const showTabInAddress = () => showTab(tabs[location.hash === "#inverse" ? 1 : 0]);
window.addEventListener("hashchange", showTabInAddress);
showTabInAddress();
$("reset-zoom").addEventListener("click", () => responseChart.resetZoom());
$("download").addEventListener("click", download);
showFrequency(frequencyInput.value);
update();
