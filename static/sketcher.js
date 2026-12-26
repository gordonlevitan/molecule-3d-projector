// A small 2D molecule sketcher drawn in SVG.
// Atoms and bonds are kept in screen pixels; toMolBlock() converts to Ångström.

const BOND_PX = 40;          // length of a drawn bond in pixels
const ANGSTROM_PER_PX = 1.5 / BOND_PX;
const HIT_ATOM = 12;
const HIT_BOND = 7;
const MOL_STEREO = { wedge: 1, hash: 6 };   // bond stereo codes in a MOL file
const SVG_NS = "http://www.w3.org/2000/svg";

const ELEMENT_COLORS = {
  N: "#2f5bd3", O: "#d33b2f", S: "#b8960b", P: "#d07a12", F: "#2a9d3c",
  Cl: "#2a9d3c", Br: "#9b3a1a", I: "#7b2a9b", H: "#555", B: "#c26b6b",
};

export class Sketcher {
  constructor(svg, { onChange } = {}) {
    this.svg = svg;
    this.onChange = onChange || (() => {});
    this.atoms = [];   // {id, el, x, y, charge}
    this.bonds = [];   // {id, a, b, order, stereo}   (a, b are atom ids; stereo is
                       // null, "wedge" or "hash", with the narrow end at a)
    this.nextId = 1;
    this.tool = { kind: "element", value: "C" };
    this.history = [];
    this.drag = null;
    this.hover = null;
    this.showNumbers = false;

    svg.addEventListener("pointerdown", (e) => this._down(e));
    svg.addEventListener("pointermove", (e) => this._move(e));
    svg.addEventListener("pointerup", (e) => this._up(e));
    svg.addEventListener("pointerleave", () => { this.hover = null; this.drag = null; this.render(); });
    this.render();
  }

  // ------------------------------------------------------------ public API

  setTool(kind, value) { this.tool = { kind, value }; }

  setShowNumbers(on) { this.showNumbers = on; this.render(); }

  isEmpty() { return this.atoms.length === 0; }

  clear() {
    if (this.isEmpty()) return;
    this._save();
    this.atoms = []; this.bonds = [];
    this._changed();
  }

  undo() {
    const prev = this.history.pop();
    if (!prev) return;
    ({ atoms: this.atoms, bonds: this.bonds, nextId: this.nextId } = JSON.parse(prev));
    this._changed();
  }

  /** Load {atoms:[{element,x,y,charge}], bonds:[{a,b,order,stereo}]} with coordinates in Ångström. */
  load(drawing) {
    this._save();
    this.atoms = []; this.bonds = [];
    const { width, height } = this._size();
    const xs = drawing.atoms.map((a) => a.x), ys = drawing.atoms.map((a) => a.y);
    const cx = (Math.min(...xs) + Math.max(...xs)) / 2;
    const cy = (Math.min(...ys) + Math.max(...ys)) / 2;
    const ids = drawing.atoms.map((a) => this._addAtom(
      width / 2 + (a.x - cx) / ANGSTROM_PER_PX,
      height / 2 - (a.y - cy) / ANGSTROM_PER_PX,
      a.element, a.charge || 0,
    ).id);
    for (const b of drawing.bonds) this._addBond(ids[b.a], ids[b.b], b.order, b.stereo);
    this.render();
    this.onChange({ fromLoad: true });
  }

  /** MDL MOL V2000 block of the drawing (heavy atoms; RDKit adds the hydrogens). */
  toMolBlock() {
    const index = new Map(this.atoms.map((a, i) => [a.id, i + 1]));
    const f = (v, w, d) => v.toFixed(d).padStart(w);
    const n = (v, w) => String(v).padStart(w);
    const lines = ["", "  MolecularProjector 2D", ""];
    lines.push(`${n(this.atoms.length, 3)}${n(this.bonds.length, 3)}  0  0  0  0  0  0  0  0999 V2000`);
    for (const a of this.atoms) {
      const x = a.x * ANGSTROM_PER_PX, y = -a.y * ANGSTROM_PER_PX;
      lines.push(`${f(x, 10, 4)}${f(y, 10, 4)}${f(0, 10, 4)} ${a.el.padEnd(3)} 0  0  0  0  0  0  0  0  0  0  0  0`);
    }
    for (const b of this.bonds) {
      lines.push(`${n(index.get(b.a), 3)}${n(index.get(b.b), 3)}${n(b.order, 3)}${n(MOL_STEREO[b.stereo] || 0, 3)}`);
    }
    const charged = this.atoms.filter((a) => a.charge);
    for (let i = 0; i < charged.length; i += 8) {
      const chunk = charged.slice(i, i + 8);
      lines.push(`M  CHG${n(chunk.length, 3)}` + chunk.map((a) => `${n(index.get(a.id), 4)}${n(a.charge, 4)}`).join(""));
    }
    lines.push("M  END");
    return lines.join("\n") + "\n";
  }

  // ------------------------------------------------------------ model helpers

  _save() {
    this.history.push(JSON.stringify({ atoms: this.atoms, bonds: this.bonds, nextId: this.nextId }));
    if (this.history.length > 100) this.history.shift();
  }

  _changed() { this.render(); this.onChange({ fromLoad: false }); }

  _addAtom(x, y, el = "C", charge = 0) {
    const atom = { id: this.nextId++, el, x, y, charge };
    this.atoms.push(atom);
    return atom;
  }

  _atom(id) { return this.atoms.find((a) => a.id === id); }

  _bondBetween(a, b) {
    return this.bonds.find((bd) => (bd.a === a && bd.b === b) || (bd.a === b && bd.b === a));
  }

  _addBond(a, b, order = 1, stereo = null) {
    if (a === b) return null;
    const existing = this._bondBetween(a, b);
    if (existing) return Object.assign(existing, { a, b, order, stereo });
    const bond = { id: this.nextId++, a, b, order, stereo: stereo || null };
    this.bonds.push(bond);
    return bond;
  }

  _setOrder(bond, order) { bond.order = order; bond.stereo = null; }

  /** Make a bond a wedge/hash; if it already is one, turn it around (narrow end on the other atom). */
  _setStereo(bond, stereo) {
    if (bond.stereo === stereo) [bond.a, bond.b] = [bond.b, bond.a];
    bond.order = 1;
    bond.stereo = stereo;
  }

  _neighbors(id) {
    return this.bonds.filter((b) => b.a === id || b.b === id).map((b) => this._atom(b.a === id ? b.b : b.a));
  }

  _hasDouble(id) {
    return this.bonds.some((b) => (b.a === id || b.b === id) && b.order >= 2);
  }

  _deleteAtom(id) {
    this.atoms = this.atoms.filter((a) => a.id !== id);
    this.bonds = this.bonds.filter((b) => b.a !== id && b.b !== id);
  }

  _deleteBond(id) {
    const bond = this.bonds.find((b) => b.id === id);
    this.bonds = this.bonds.filter((b) => b.id !== id);
    // Remove atoms left alone by the deletion, like other sketchers do.
    for (const aid of [bond.a, bond.b]) {
      if (this._neighbors(aid).length === 0) this._deleteAtom(aid);
    }
  }

  _atomNear(x, y, radius = HIT_ATOM, except = null) {
    let best = null, bestD = radius;
    for (const a of this.atoms) {
      if (a.id === except) continue;
      const d = Math.hypot(a.x - x, a.y - y);
      if (d <= bestD) { best = a; bestD = d; }
    }
    return best;
  }

  _bondNear(x, y) {
    let best = null, bestD = HIT_BOND;
    for (const b of this.bonds) {
      const p = this._atom(b.a), q = this._atom(b.b);
      const dx = q.x - p.x, dy = q.y - p.y;
      const len2 = dx * dx + dy * dy || 1;
      const t = Math.max(0, Math.min(1, ((x - p.x) * dx + (y - p.y) * dy) / len2));
      const d = Math.hypot(p.x + t * dx - x, p.y + t * dy - y);
      if (d <= bestD) { best = b; bestD = d; }
    }
    return best;
  }

  _hit(x, y) {
    const atom = this._atomNear(x, y);
    if (atom) return { atom };
    const bond = this._bondNear(x, y);
    if (bond) return { bond };
    return {};
  }

  /** Best direction (radians) for a new bond leaving atom `a`. */
  _freeAngle(a, order = 1) {
    const nbrs = this._neighbors(a.id);
    if (nbrs.length === 0) return -Math.PI / 6;
    const angles = nbrs.map((n) => Math.atan2(n.y - a.y, n.x - a.x)).sort((p, q) => p - q);
    if (nbrs.length === 1) {
      const base = angles[0];
      const linear = order === 3 || this.bonds.some((b) => (b.a === a.id || b.b === a.id) && b.order === 3);
      if (linear) return base + Math.PI;
      // Zig-zag: of the two 120° choices, take the one farther from other atoms.
      const options = [base + (2 * Math.PI) / 3, base - (2 * Math.PI) / 3];
      const crowd = (ang) => {
        const x = a.x + BOND_PX * Math.cos(ang), y = a.y + BOND_PX * Math.sin(ang);
        return Math.min(...this.atoms.filter((o) => o.id !== a.id).map((o) => Math.hypot(o.x - x, o.y - y)));
      };
      return crowd(options[0]) >= crowd(options[1]) ? options[0] : options[1];
    }
    // Middle of the largest empty gap between neighbours.
    let bestGap = -1, bestAngle = 0;
    for (let i = 0; i < angles.length; i++) {
      const start = angles[i];
      const end = i + 1 < angles.length ? angles[i + 1] : angles[0] + 2 * Math.PI;
      if (end - start > bestGap) { bestGap = end - start; bestAngle = start + (end - start) / 2; }
    }
    return bestAngle;
  }

  _growFrom(atom, el, order, stereo = null) {
    const ang = this._freeAngle(atom, order);
    const x = atom.x + BOND_PX * Math.cos(ang), y = atom.y + BOND_PX * Math.sin(ang);
    const target = this._atomNear(x, y, HIT_ATOM, atom.id) || this._addAtom(x, y, el);
    this._addBond(atom.id, target.id, order, stereo);
  }

  /** Put an atom at (x, y), reusing an existing one that is already there. */
  _atomAt(x, y) {
    return this._atomNear(x, y, 8) || this._addAtom(x, y, "C");
  }

  _addRing(size, aromatic, hit, x, y) {
    const R = BOND_PX / (2 * Math.sin(Math.PI / size));
    let points;
    if (hit.bond) {
      // Fuse on the bond, on the side with fewer atoms.
      const p = this._atom(hit.bond.a), q = this._atom(hit.bond.b);
      const mx = (p.x + q.x) / 2, my = (p.y + q.y) / 2;
      let nx = -(q.y - p.y) / BOND_PX, ny = (q.x - p.x) / BOND_PX;
      const apothem = R * Math.cos(Math.PI / size);
      const count = (sx, sy) => this.atoms.filter((a) => (a.x - mx) * sx + (a.y - my) * sy > 1).length;
      if (count(nx, ny) > count(-nx, -ny)) { nx = -nx; ny = -ny; }
      const cx = mx + nx * apothem, cy = my + ny * apothem;
      const start = Math.atan2(p.y - cy, p.x - cx);
      let step = Math.atan2(q.y - cy, q.x - cx) - start;
      step = Math.atan2(Math.sin(step), Math.cos(step)); // ±2π/size, toward q
      points = [...Array(size)].map((_, i) => {
        const ang = start + step * i;
        return [cx + R * Math.cos(ang), cy + R * Math.sin(ang)];
      });
    } else if (hit.atom) {
      // Ring that shares this atom, pointing into free space.
      const a = hit.atom;
      const ang = this._neighbors(a.id).length ? this._freeAngle(a) : -Math.PI / 2;
      const cx = a.x + R * Math.cos(ang), cy = a.y + R * Math.sin(ang);
      const start = ang + Math.PI;
      points = [...Array(size)].map((_, i) => [cx + R * Math.cos(start + (2 * Math.PI * i) / size),
                                               cy + R * Math.sin(start + (2 * Math.PI * i) / size)]);
    } else {
      points = [...Array(size)].map((_, i) => {
        const ang = -Math.PI / 2 + (2 * Math.PI * i) / size;
        return [x + R * Math.cos(ang), y + R * Math.sin(ang)];
      });
    }
    const ring = points.map(([px, py]) => this._atomAt(px, py));
    for (let i = 0; i < size; i++) {
      const a = ring[i], b = ring[(i + 1) % size];
      const existing = this._bondBetween(a.id, b.id);
      if (existing) continue;
      // Alternate double bonds, never two double bonds on one atom (works for fused rings too).
      const order = aromatic && !this._hasDouble(a.id) && !this._hasDouble(b.id) ? 2 : 1;
      this._addBond(a.id, b.id, order);
    }
  }

  // ------------------------------------------------------------ pointer handling

  _point(e) {
    const r = this.svg.getBoundingClientRect();
    return { x: e.clientX - r.left, y: e.clientY - r.top };
  }

  _size() {
    const r = this.svg.getBoundingClientRect();
    return { width: r.width || 600, height: r.height || 450 };
  }

  _down(e) {
    const p = this._point(e);
    this.svg.setPointerCapture?.(e.pointerId);
    this.drag = { start: p, now: p, hit: this._hit(p.x, p.y), moved: false };
    if (this.tool.kind === "move" && this.drag.hit.atom) this._save();
  }

  _move(e) {
    const p = this._point(e);
    if (!this.drag) {
      const hit = this._hit(p.x, p.y);
      this.hover = hit.atom ? { atom: hit.atom.id } : hit.bond ? { bond: hit.bond.id } : null;
      this.render();
      return;
    }
    this.drag.now = p;
    if (Math.hypot(p.x - this.drag.start.x, p.y - this.drag.start.y) > 6) this.drag.moved = true;
    if (this.tool.kind === "move" && this.drag.hit.atom) {
      this.drag.hit.atom.x = p.x; this.drag.hit.atom.y = p.y;
    }
    this.render();
  }

  /** Where a bond dragged from `from` toward the pointer ends: an atom or a snapped point. */
  _dragTarget(from, p) {
    const target = this._atomNear(p.x, p.y, HIT_ATOM, from.id);
    if (target) return { atom: target, x: target.x, y: target.y };
    const step = Math.PI / 12; // snap to 15°
    const ang = Math.round(Math.atan2(p.y - from.y, p.x - from.x) / step) * step;
    return { x: from.x + BOND_PX * Math.cos(ang), y: from.y + BOND_PX * Math.sin(ang) };
  }

  _up(e) {
    const drag = this.drag;
    this.drag = null;
    if (!drag) return;
    const { kind, value } = this.tool;
    const { atom, bond } = drag.hit;
    const p = drag.start;

    if (kind === "move") { if (atom && drag.moved) this._changed(); return; }

    if (drag.moved && atom && ["element", "bond", "stereo"].includes(kind)) {
      this._save();
      const t = this._dragTarget(atom, drag.now);
      const el = kind === "element" ? value : "C";
      const end = t.atom || this._addAtom(t.x, t.y, el);
      this._addBond(atom.id, end.id, kind === "bond" ? value : 1, kind === "stereo" ? value : null);
      return this._changed();
    }
    if (drag.moved) { this.render(); return; }

    this._save();
    if (kind === "element") {
      if (atom) {
        if (atom.el === value) this._growFrom(atom, "C", 1);
        else atom.el = value;
      } else if (bond) {
        this._setOrder(bond, bond.order % 3 + 1);
      } else {
        this._addAtom(p.x, p.y, value);
      }
    } else if (kind === "bond") {
      if (bond) this._setOrder(bond, value === 1 && !bond.stereo ? bond.order % 3 + 1 : value);
      else if (atom) this._growFrom(atom, "C", value);
      else {
        const a = this._addAtom(p.x - BOND_PX * Math.cos(Math.PI / 6) / 2, p.y + BOND_PX / 4);
        const b = this._addAtom(a.x + BOND_PX * Math.cos(Math.PI / 6), a.y - BOND_PX / 2);
        this._addBond(a.id, b.id, value);
      }
    } else if (kind === "stereo") {
      if (bond) this._setStereo(bond, value);
      else if (atom) this._growFrom(atom, "C", 1, value);
      else { this.history.pop(); return; }
    } else if (kind === "ring") {
      this._addRing(value.size, value.aromatic, drag.hit, p.x, p.y);
    } else if (kind === "charge") {
      if (!atom) { this.history.pop(); return; }
      atom.charge += value;
    } else if (kind === "erase") {
      if (atom) this._deleteAtom(atom.id);
      else if (bond) this._deleteBond(bond.id);
      else { this.history.pop(); return; }
    }
    this._changed();
  }

  // ------------------------------------------------------------ drawing

  _el(name, attrs, parent) {
    const node = document.createElementNS(SVG_NS, name);
    for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
    parent.appendChild(node);
    return node;
  }

  _labelled(a) {
    return a.el !== "C" || a.charge !== 0 || this._neighbors(a.id).length === 0;
  }

  _line(g, x1, y1, x2, y2, cls = "bond") {
    this._el("line", { x1, y1, x2, y2, class: cls }, g);
  }

  /** Wedge (filled triangle) or hash (short lines), narrow at (x1, y1). */
  _stereoBond(g, stereo, x1, y1, x2, y2) {
    const len = Math.hypot(x2 - x1, y2 - y1) || 1;
    const nx = -(y2 - y1) / len, ny = (x2 - x1) / len;
    const W = 5; // half width of the wide end
    if (stereo === "wedge") {
      this._el("polygon", {
        points: `${x1},${y1} ${x2 + nx * W},${y2 + ny * W} ${x2 - nx * W},${y2 - ny * W}`, class: "wedge",
      }, g);
      return;
    }
    const steps = Math.max(4, Math.round(len / 5));
    for (let i = 1; i <= steps; i++) {
      const t = i / steps, x = x1 + (x2 - x1) * t, y = y1 + (y2 - y1) * t;
      this._line(g, x + nx * W * t, y + ny * W * t, x - nx * W * t, y - ny * W * t, "hash");
    }
  }

  render() {
    const svg = this.svg;
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    const g = this._el("g", {}, svg);

    for (const b of this.bonds) {
      const p = this._atom(b.a), q = this._atom(b.b);
      let x1 = p.x, y1 = p.y, x2 = q.x, y2 = q.y;
      const len = Math.hypot(x2 - x1, y2 - y1) || 1;
      const ux = (x2 - x1) / len, uy = (y2 - y1) / len;
      // Leave room for the atom symbols.
      if (this._labelled(p)) { x1 += ux * 9; y1 += uy * 9; }
      if (this._labelled(q)) { x2 -= ux * 9; y2 -= uy * 9; }
      const nx = -uy, ny = ux;
      if (this.hover?.bond === b.id) this._line(g, x1, y1, x2, y2, "bond-hover");
      if (b.stereo) this._stereoBond(g, b.stereo, x1, y1, x2, y2);
      else if (b.order === 1) this._line(g, x1, y1, x2, y2);
      else if (b.order === 2) {
        this._line(g, x1 + nx * 2.5, y1 + ny * 2.5, x2 + nx * 2.5, y2 + ny * 2.5);
        this._line(g, x1 - nx * 2.5, y1 - ny * 2.5, x2 - nx * 2.5, y2 - ny * 2.5);
      } else {
        this._line(g, x1, y1, x2, y2);
        this._line(g, x1 + nx * 4, y1 + ny * 4, x2 + nx * 4, y2 + ny * 4);
        this._line(g, x1 - nx * 4, y1 - ny * 4, x2 - nx * 4, y2 - ny * 4);
      }
    }

    for (const a of this.atoms) {
      if (this.hover?.atom === a.id) this._el("circle", { cx: a.x, cy: a.y, r: 11, class: "atom-hover" }, g);
      if (!this._labelled(a)) continue;
      const text = this._el("text", {
        x: a.x, y: a.y, class: "atom-label", fill: ELEMENT_COLORS[a.el] || "#222",
        "text-anchor": "middle", "dominant-baseline": "central",
      }, g);
      text.textContent = a.el;
      if (a.charge) {
        const sign = a.charge > 0 ? "+" : "−";
        const c = this._el("text", { x: a.x + 9 + 3 * (a.el.length - 1), y: a.y - 8, class: "atom-charge" }, g);
        c.textContent = Math.abs(a.charge) > 1 ? `${Math.abs(a.charge)}${sign}` : sign;
      }
    }

    if (this.showNumbers) {
      this.atoms.forEach((a, i) => {
        const ang = this._freeAngle(a);
        const t = this._el("text", {
          x: a.x + 14 * Math.cos(ang), y: a.y + 14 * Math.sin(ang), class: "atom-number",
          "text-anchor": "middle", "dominant-baseline": "central",
        }, g);
        t.textContent = i + 1;
      });
    }

    // Preview of the bond being dragged.
    const d = this.drag;
    if (d && d.moved && d.hit.atom && ["element", "bond", "stereo"].includes(this.tool.kind)) {
      const t = this._dragTarget(d.hit.atom, d.now);
      this._line(g, d.hit.atom.x, d.hit.atom.y, t.x, t.y, "bond-preview");
    }

    if (!this.atoms.length) {
      const t = this._el("text", { x: "50%", y: "50%", class: "placeholder", "text-anchor": "middle" }, g);
      t.textContent = "Click to place an atom, drag from an atom to draw a bond";
    }
  }
}
