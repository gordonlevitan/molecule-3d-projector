import { Sketcher } from "./sketcher.js";

const $ = (sel) => document.querySelector(sel);

let loadedSmiles = null;   // SMILES the drawing came from (keeps its stereochemistry)
let result = null;         // last answer from /api/3d
let seed = 42;
let conformers = 10;   // 1 = a random shape ("Another conformer")
let viewer = null;
let style = "ballstick";

const sketcher = new Sketcher($("#sketch"), {
  onChange: ({ fromLoad }) => { if (!fromLoad) loadedSmiles = null; },
});

// ---------------------------------------------------------------- toolbar

$("#toolbar").addEventListener("click", (e) => {
  const btn = e.target.closest("button[data-kind]");
  if (!btn) return;
  document.querySelectorAll("#toolbar button[data-kind]").forEach((b) => b.classList.remove("active"));
  btn.classList.add("active");
  const { kind, value } = btn.dataset;
  if (kind === "bond") sketcher.setTool(kind, Number(value));
  else if (kind === "charge") sketcher.setTool(kind, Number(value));
  else if (kind === "ring") sketcher.setTool(kind, { size: parseInt(value, 10), aromatic: value.endsWith("a") });
  else sketcher.setTool(kind, value);
});

$("#show-numbers").addEventListener("change", (e) => sketcher.setShowNumbers(e.target.checked));
$("#undo").addEventListener("click", () => sketcher.undo());
$("#clear").addEventListener("click", () => sketcher.clear());
document.addEventListener("keydown", (e) => {
  if ((e.ctrlKey || e.metaKey) && e.key === "z" && document.activeElement.tagName !== "INPUT") {
    e.preventDefault();
    sketcher.undo();
  }
});

// ---------------------------------------------------------------- server calls

async function post(url, body) {
  const res = await fetch(url, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  const data = await res.json();
  if (!res.ok) throw new Error(data.error || `Server error ${res.status}`);
  return data;
}

function showError(message) {
  const box = $("#error");
  box.textContent = message || "";
  box.hidden = !message;
}

async function loadSmiles(smiles) {
  showError("");
  try {
    const drawing = await post("/api/drawing", { smiles });
    sketcher.load(drawing);
    loadedSmiles = smiles;
    seed = 42;
    conformers = 10;
    $("#smiles").value = smiles;
    await generate();
  } catch (err) {
    showError(err.message);
  }
}

async function generate() {
  showError("");
  const body = loadedSmiles ? { smiles: loadedSmiles } : { molblock: sketcher.toMolBlock() };
  if (!loadedSmiles && sketcher.isEmpty()) return showError("The drawing is empty. Draw a molecule first.");
  body.seed = seed;
  body.conformers = conformers;
  const btn = $("#generate");
  btn.disabled = true;
  btn.textContent = "Generating…";
  try {
    result = await post("/api/3d", body);
    show3D();
    showInfo();
  } catch (err) {
    showError(err.message);
  } finally {
    btn.disabled = false;
    btn.textContent = "Generate 3D →";
  }
}

$("#load-smiles").addEventListener("click", () => loadSmiles($("#smiles").value));
$("#smiles").addEventListener("keydown", (e) => { if (e.key === "Enter") loadSmiles($("#smiles").value); });
$("#examples").addEventListener("change", (e) => {
  if (e.target.value) loadSmiles(e.target.value);
  e.target.value = "";
});
$("#generate").addEventListener("click", () => { seed = 42; conformers = 10; generate(); });
$("#reseed").addEventListener("click", () => {
  if (!result) return;
  seed = Math.floor(Math.random() * 1e6);
  conformers = 1;
  generate();
});

// ---------------------------------------------------------------- 3D viewer

const STYLES = {
  ballstick: { stick: { radius: 0.14, colorscheme: "Jmol" }, sphere: { scale: 0.25, colorscheme: "Jmol" } },
  stick: { stick: { radius: 0.2, colorscheme: "Jmol" } },
  sphere: { sphere: { colorscheme: "Jmol" } },
  line: { line: { colorscheme: "Jmol" } },
};

function applyStyle() {
  if (!viewer) return;
  viewer.setStyle({}, STYLES[style]);
  if (!$("#show-h").checked) viewer.setStyle({ elem: "H" }, {});
  viewer.render();
}

function show3D() {
  if (typeof $3Dmol === "undefined") {
    return showError("The 3D viewer (3Dmol.js) could not be loaded. Check your internet connection.");
  }
  if (!viewer) {
    $("#viewer").innerHTML = "";
    viewer = $3Dmol.createViewer($("#viewer"), { backgroundColor: "white" });
  }
  viewer.clear();
  viewer.addModel(result.files.mol, "sdf");   // 3Dmol reads MOL blocks with its "sdf" parser
  applyStyle();
  viewer.zoomTo();
  viewer.zoom(0.9);
  viewer.render();
  viewer.spin($("#spin").checked ? "y" : false);
}

$("#view-controls").addEventListener("click", (e) => {
  const btn = e.target.closest("button[data-style]");
  if (!btn) return;
  document.querySelectorAll("#view-controls button[data-style]").forEach((b) => b.classList.remove("active"));
  btn.classList.add("active");
  style = btn.dataset.style;
  applyStyle();
});
$("#show-h").addEventListener("change", applyStyle);
$("#spin").addEventListener("change", () => viewer && viewer.spin($("#spin").checked ? "y" : false));

// ---------------------------------------------------------------- info and downloads

/** "C2 (R), C5 (S, not defined in the drawing)" */
function stereoText(centers) {
  if (!centers.length) return "none";
  return centers
    .map((c) => `${c.element}${c.atom} (${c.label}${c.defined ? "" : ", not defined: chosen by the program"})`)
    .join(", ");
}

function showInfo() {
  $("#i-formula").textContent = result.formula;
  $("#i-mw").textContent = `${result.molecular_weight.toFixed(2)} g/mol`;
  $("#i-smiles").textContent = result.smiles;
  $("#i-atoms").textContent = `${result.num_atoms} (${result.num_heavy_atoms} heavy atoms)`;
  $("#i-stereo").textContent = stereoText(result.stereocenters);
  $("#i-energy").textContent = result.energy === null
    ? `not available (${result.forcefield})`
    : `${result.energy.toFixed(2)} kcal/mol (${result.forcefield})`;
  $("#info").hidden = false;
  $("#downloads").hidden = false;
}

$("#downloads").addEventListener("click", (e) => {
  const fmt = e.target.dataset?.fmt;
  if (!fmt || !result) return;
  const blob = new Blob([result.files[fmt]], { type: "chemical/x-mdl-molfile" });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = `${result.formula.replace(/[^A-Za-z0-9]/g, "")}.${fmt}`;
  a.click();
  URL.revokeObjectURL(a.href);
});
