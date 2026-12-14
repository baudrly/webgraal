import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { Strands } from './strands.js';
import { Rng } from '../core/rng.js';

const PALETTE = ['#4de5cf', '#ff8295', '#a38aff', '#ffc463', '#4cbaff', '#ed86ed', '#a3df69', '#ff9262',
  '#66dcff', '#f667b0', '#919fff', '#f2e783'].map(hex => new THREE.Color(hex));
const LOOSE = new THREE.Color('#a79bd2'), CELL = 2.4, BOND = 1, LINK = 3.2, TERRITORIES = 64, TERRITORY_MIN = 6;

/** Stable chromosome or contig hue for the scaffold ribbon. */
export function hueColor(key, light = 0.62) { return new THREE.Color().setHSL((key * 0.61803398875) % 1, 0.78, light); }

/**
 * Contact-driven 3D embedding. Beads (fixed groups of bins) are particles; beads that are consecutive in a
 * scaffold are bonded, and each bead is weakly drawn to its strongest contact partners. As scaffolding joins
 * contigs the bonded strands grow and the cloud resolves into chromosome-like threads. It is a picture of the
 * contact graph, not a structure prediction.
 */
export class Fold3D {
  constructor(host) {
    this.host = host; this.n = 0; this.still = matchMedia('(prefers-reduced-motion: reduce)').matches;
    this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
    this.renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
    host.prepend(this.renderer.domElement);
    this.scene = new THREE.Scene();
    this.strands = new Strands(this.scene);
    this.focus = -1;
    this.paths = [];
    this.camera = new THREE.PerspectiveCamera(42, 1, 0.1, 2000);
    this.orbit = new OrbitControls(this.camera, this.renderer.domElement);
    Object.assign(this.orbit, { enableDamping: true, autoRotate: !this.still, autoRotateSpeed: .42 });
    this.orbit.addEventListener('start', () => { this.follow = false; });
    this.key = host.querySelector('#foldKey');
    this.key.onclick = event => {
      const button = event.target.closest('button');
      if (button) this.isolate(+button.value === this.focus ? -1 : +button.value);
    };
    this.select = host.querySelector('select');
    this.select.onchange = () => this.isolate(Number(this.select.value));
    const spin = host.querySelector('#foldSpin');
    const syncSpin = () => spin.setAttribute('aria-pressed', String(this.orbit.autoRotate));
    spin.onclick = () => { this.orbit.autoRotate = !this.orbit.autoRotate; syncSpin(); };
    syncSpin();
    host.querySelector('#foldFit').onclick = () => this.fit();
    const expand = host.querySelector('#foldExpand');
    expand.onclick = () => {
      if (document.fullscreenElement) document.exitFullscreen();
      else host.requestFullscreen();
    };
    expand.hidden = !document.fullscreenEnabled;
    document.addEventListener('fullscreenchange', () => {
      expand.title = expand.ariaLabel = document.fullscreenElement ? 'Exit full screen' : 'Full screen';
    });
    new ResizeObserver(() => this.resize()).observe(host);
    this.resize();
  }

  resize() {
    const w = Math.max(64, this.host.clientWidth), h = Math.max(64, this.host.clientHeight);
    this.renderer.setSize(w, h);
    this.margin = Math.min(1.38, 1.04 + 43 / h);
    this.snapView = true;
    this.camera.aspect = w / h; this.camera.updateProjectionMatrix();
  }

  /** Install a dataset: bead count, bin→bead map and the static contact links (pairs of bead ids). */
  setData({ nBeads, beadOfBin, links }) {
    const n = this.n = nBeads, R = this.radius = 1.7 * Math.cbrt(n) + 2;
    Object.assign(this, { beadOfBin, links, home: new Int32Array(n).fill(-1), pos: new Float32Array(3 * n), vel: new Float32Array(3 * n), force: new Float32Array(3 * n), bonds: new Int32Array(0), nBonds: 0 });
    const rng = new Rng(119);
    for (let i = 0; i < n; i++) {
      // uniform in a ball
      const u = rng.f() * 2 - 1, a = rng.f() * 6.2832, r = R * Math.cbrt(rng.f()), s = Math.sqrt(1 - u * u);
      this.pos.set([r * s * Math.cos(a), r * s * Math.sin(a), r * u], 3 * i);
    }
    this.paths = [];
    this.focus = -1;
    this.key.replaceChildren();
    this.select.replaceChildren(new Option('All scaffolds', '-1'));
    this.fit();
    this.gridSize = Math.max(8, Math.ceil(4 * R / CELL)); this.cellHead = new Int32Array(this.gridSize ** 3); this.cellNext = new Int32Array(n);
    this.heat = 1;
  }

  /** Fit the visible strands. Keep following their centre until the user takes control. */
  fit() {
    this.follow = true;
    this.camera.position.set(.72, .32, 1).normalize().multiplyScalar(this.radius * 3.3);
    this.orbit.target.set(0, 0, 0);
    this.orbit.minDistance = 1;
    this.orbit.maxDistance = this.radius * 15;
    this.orbit.update();
    this.snapView = true;
  }

  isolate(index) {
    this.dirty = true;
    this.focus = index;
    this.select.value = String(index);
    this._legend();
    this.strands.setPaths(index < 0 ? this.paths : [this.paths[index]]);
    this.fit();
  }

  /** Quick access to the six longest scaffolds. The menu also lists shorter ones. */
  _legend() {
    const n = Math.min(this.paths.length, 6);
    while (this.key.childElementCount > n) this.key.lastChild.remove();
    for (let i = 0; i < n; i++) {
      let button = this.key.children[i];
      if (!button) {
        button = document.createElement('button');
        button.value = String(i);
        button.textContent = String(i + 1);
        button.setAttribute('aria-label', 'Scaffold ' + (i + 1));
        this.key.append(button);
      }
      button.style.setProperty('--tint', '#' + this.paths[i].color.getHexString());
      button.title = this.focus === i ? 'Show all scaffolds' : 'Isolate scaffold ' + (i + 1);
      button.setAttribute('aria-pressed', String(this.focus === i));
    }
  }

  /** Rebuild the visual paths and physical bonds from the same bead order. */
  setLayout({ order, counts, circular }) {
    if (!this.n) return;
    const { beadOfBin, n } = this, bonds = [], size = new Int32Array(n);
    const firstLayout = !this.paths.length;
    this.paths = [];
    this.home.fill(-1);
    for (let s = 0, a = 0; s < counts.length; a += counts[s++]) {
      const ids = [];
      for (let i = a; i < a + counts[s]; i++) {
        const b = beadOfBin[order[i]];
        if (b !== ids.at(-1)) ids.push(b);
      }
      if (circular?.[s] && ids.length > 1 && ids[0] === ids.at(-1)) ids.pop();
      const closed = !!circular?.[s] && ids.length > 2;
      for (let i = 1; i < ids.length; i++) bonds.push(ids[i-1], ids[i]);
      if (closed) bonds.push(ids.at(-1), ids[0]);
      const color = ids.length === 1 ? LOOSE : PALETTE[s % PALETTE.length];
      this.paths.push({ ids, closed, color });
      for (const b of ids) if (ids.length > size[b]) {
        size[b] = ids.length;
        this.home[b] = ids.length >= TERRITORY_MIN && s < TERRITORIES ? s : -1;
      }
    }
    this.bonds = Int32Array.from(bonds); this.nBonds = bonds.length >> 1;
    if (this.select.options.length !== counts.length + 1) {
      const options = document.createDocumentFragment();
      options.append(new Option('All scaffolds', '-1'));
      for (let s = 0; s < counts.length; s++) options.append(new Option('Scaffold ' + (s + 1), String(s)));
      this.select.replaceChildren(options);
    }
    if (this.focus >= counts.length) { this.focus = -1; this.fit(); }
    this._legend();
    this.select.value = String(this.focus);
    this.strands.setPaths(this.focus < 0 ? this.paths : [this.paths[this.focus]]);
    this.heat = Math.max(this.heat, 0.5);
    if (firstLayout) for (let i = 0; i < 35; i++) this._relax();
    this.dirty = true;
  }

  /** One relaxation step: springs along bonds and links, short-range repulsion on a hash grid, weak centring. */
  _relax() {
    this.dirty = true;
    const { n, pos, vel, force, bonds, links, gridSize: G, cellHead, cellNext, radius } = this;
    force.fill(0);
    const spring = (pairs, count, rest, k, pullOnly) => {
      for (let e = 0; e < count; e++) {
        const a = 3 * pairs[2 * e], b = 3 * pairs[2 * e + 1], dx = pos[b] - pos[a], dy = pos[b + 1] - pos[a + 1], dz = pos[b + 2] - pos[a + 2];
        const d = Math.sqrt(dx * dx + dy * dy + dz * dz) + 1e-6;
        if (pullOnly && d < rest) continue;
        const f = k * (d - rest) / d;
        force[a] += f * dx; force[a + 1] += f * dy; force[a + 2] += f * dz; force[b] -= f * dx; force[b + 1] -= f * dy; force[b + 2] -= f * dz;
      }
    };
    spring(bonds, this.nBonds, BOND, 0.5, false);
    spring(links, links.length >> 1, LINK, 0.008, true);
    cellHead.fill(-1);
    const half = G >> 1, cell = (v) => Math.min(G - 1, Math.max(0, Math.floor(v / CELL) + half));
    for (let i = 0; i < n; i++) { const c = (cell(pos[3 * i]) * G + cell(pos[3 * i + 1])) * G + cell(pos[3 * i + 2]); cellNext[i] = cellHead[c]; cellHead[c] = i; }
    for (let i = 0; i < n; i++) {
      const px = pos[3 * i], py = pos[3 * i + 1], pz = pos[3 * i + 2], cx = cell(px), cy = cell(py), cz = cell(pz);
      for (let x = Math.max(0, cx - 1); x <= Math.min(G - 1, cx + 1); x++) for (let y = Math.max(0, cy - 1); y <= Math.min(G - 1, cy + 1); y++) for (let z = Math.max(0, cz - 1); z <= Math.min(G - 1, cz + 1); z++) {
        for (let j = cellHead[(x * G + y) * G + z]; j >= 0; j = cellNext[j]) {
          if (j <= i) continue;
          const dx = pos[3 * j] - px, dy = pos[3 * j + 1] - py, dz = pos[3 * j + 2] - pz, d2 = dx * dx + dy * dy + dz * dz;
          if (d2 >= CELL * CELL || d2 === 0) continue;
          const d = Math.sqrt(d2), f = 0.35 * (CELL - d) / d;
          force[3 * i] -= f * dx; force[3 * i + 1] -= f * dy; force[3 * i + 2] -= f * dz; force[3 * j] += f * dx; force[3 * j + 1] += f * dy; force[3 * j + 2] += f * dz;
        }
      }
    }
    // territories: beads lean toward their scaffold's centroid and large scaffolds push each other apart
    const cen = this.cen ??= new Float32Array(4 * TERRITORIES), home = this.home;
    cen.fill(0);
    for (let i = 0; i < n; i++) { const s = home[i]; if (s >= 0) { cen[4 * s] += pos[3 * i]; cen[4 * s + 1] += pos[3 * i + 1]; cen[4 * s + 2] += pos[3 * i + 2]; cen[4 * s + 3]++; } }
    for (let s = 0; s < TERRITORIES; s++) if (cen[4 * s + 3]) for (let k = 0; k < 3; k++) cen[4 * s + k] /= cen[4 * s + 3];
    const push = this.push ??= new Float32Array(3 * TERRITORIES);
    push.fill(0);
    for (let a = 0; a < TERRITORIES; a++) {
      if (!cen[4 * a + 3]) continue;
      for (let b = a + 1; b < TERRITORIES; b++) {
        if (!cen[4 * b + 3]) continue;
        const dx = cen[4 * a] - cen[4 * b], dy = cen[4 * a + 1] - cen[4 * b + 1], dz = cen[4 * a + 2] - cen[4 * b + 2], d = Math.sqrt(dx * dx + dy * dy + dz * dz) + 0.5;
        const reach = 1.3 * (Math.cbrt(cen[4 * a + 3]) + Math.cbrt(cen[4 * b + 3])) * CELL * 0.6;
        if (d >= reach) continue;
        const f = 0.03 * (reach - d) / d;
        push[3 * a] += f * dx; push[3 * a + 1] += f * dy; push[3 * a + 2] += f * dz; push[3 * b] -= f * dx; push[3 * b + 1] -= f * dy; push[3 * b + 2] -= f * dz;
      }
    }
    for (let i = 0; i < n; i++) {
      const s = home[i];
      if (s >= 0) for (let k = 0; k < 3; k++) force[3 * i + k] += push[3 * s + k] + 0.004 * (cen[4 * s + k] - pos[3 * i + k]);
    }
    const pull = 0.01 / radius;
    for (let k = 0; k < 3 * n; k++) { vel[k] = (vel[k] + force[k] - pull * pos[k]) * 0.82; pos[k] += Math.max(-0.6, Math.min(0.6, vel[k])); }
  }

  /** Fit a bounding sphere around just the visible beads, independent of orbit angle. */
  _frameView() {
    const { pos, strands, camera, orbit } = this;
    const center = new THREE.Vector3();
    let count = 0;
    for (const path of strands.paths) for (const i of path.ids) {
      center.x += pos[3*i]; center.y += pos[3*i+1]; center.z += pos[3*i+2]; count++;
    }
    center.divideScalar(count);
    let r2 = 0;
    for (const path of strands.paths) for (const i of path.ids) {
      r2 = Math.max(r2, (pos[3*i]-center.x)**2 + (pos[3*i+1]-center.y)**2 + (pos[3*i+2]-center.z)**2);
    }
    this.span = Math.max(1, Math.sqrt(r2) + .5);
    if (!this.follow) return;
    const angle = Math.atan(Math.tan(THREE.MathUtils.degToRad(camera.fov / 2)) * Math.min(1, camera.aspect));
    const distance = this.span * this.margin / Math.sin(angle);
    const delta = camera.position.clone().sub(orbit.target), t = this.snapView ? 1 : .075;
    delta.setLength(THREE.MathUtils.lerp(delta.length(), distance, t));
    orbit.target.lerp(center, t);
    camera.position.copy(orbit.target).add(delta);
    this.snapView = false;
  }

  /** Advance the embedding and update reusable tube buffers only while particles move. */
  frame(steps = 2) {
    if (!this.paths.length) return;
    if (this.heat > .02 && steps) {
      for (let s = 0; s < steps; s++) this._relax();
      this.heat *= .994;
      this.dirty = true;
    }
    if (this.dirty) {
      this.strands.update(this.pos, .245);
      this.dirty = false;
    }
    this._frameView();
    this.orbit.update();
    this.strands.material.uniforms.center.value = this.orbit.getDistance();
    this.strands.material.uniforms.depth.value = this.span;
    this.renderer.render(this.scene, this.camera);
  }
}
