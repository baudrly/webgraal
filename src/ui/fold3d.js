import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { EffectComposer } from 'three/addons/postprocessing/EffectComposer.js';
import { RenderPass } from 'three/addons/postprocessing/RenderPass.js';
import { UnrealBloomPass } from 'three/addons/postprocessing/UnrealBloomPass.js';
import { OutputPass } from 'three/addons/postprocessing/OutputPass.js';

const LOOSE = new THREE.Color('#6f679c'), CELL = 2.4, BOND = 1, LINK = 3.2, TERRITORIES = 64, TERRITORY_MIN = 6;

/** Stable hue per scaffold, keyed by its smallest bead so the larger partner keeps its colour through a join. */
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
    this.renderer = new THREE.WebGLRenderer({ antialias: true });
    this.renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
    host.prepend(this.renderer.domElement);
    this.scene = new THREE.Scene(); this.scene.background = new THREE.Color('#1b1638');
    this.scene.fog = new THREE.FogExp2('#1b1638', 0.012);
    this.camera = new THREE.PerspectiveCamera(42, 1, 0.1, 2000);
    this.orbit = new OrbitControls(this.camera, this.renderer.domElement);
    Object.assign(this.orbit, { enableDamping: true, autoRotate: !this.still, autoRotateSpeed: 0.6 });
    this.composer = new EffectComposer(this.renderer);
    this.composer.addPass(new RenderPass(this.scene, this.camera));
    this.composer.addPass(this.bloom = new UnrealBloomPass(new THREE.Vector2(256, 256), 0.32, 0.5, 0.2));
    this.composer.addPass(new OutputPass());
    new ResizeObserver(() => this.resize()).observe(host);
    this.resize();
  }

  resize() {
    const w = Math.max(64, this.host.clientWidth), h = Math.max(64, this.host.clientHeight);
    this.renderer.setSize(w, h); this.composer.setSize(w, h);
    this.camera.aspect = w / h; this.camera.updateProjectionMatrix();
  }

  /** Install a dataset: bead count, bin→bead map and the static contact links (pairs of bead ids). */
  setData({ nBeads, beadOfBin, links }) {
    for (const o of [this.points, this.lines]) if (o) { this.scene.remove(o); o.geometry.dispose(); o.material.dispose(); }
    const n = this.n = nBeads, R = this.radius = 1.7 * Math.cbrt(n) + 2;
    Object.assign(this, { beadOfBin, links, linePos: null, home: new Int32Array(n).fill(-1), pos: new Float32Array(3 * n), vel: new Float32Array(3 * n), force: new Float32Array(3 * n), bonds: new Int32Array(0), nBonds: 0 });
    for (let i = 0; i < n; i++) {
      // uniform in a ball
      const u = Math.random() * 2 - 1, a = Math.random() * 6.2832, r = R * Math.cbrt(Math.random()), s = Math.sqrt(1 - u * u);
      this.pos.set([r * s * Math.cos(a), r * s * Math.sin(a), r * u], 3 * i);
    }
    this.colors = new Float32Array(3 * n);
    const pg = new THREE.BufferGeometry();
    pg.setAttribute('position', new THREE.BufferAttribute(this.pos, 3)); pg.setAttribute('color', new THREE.BufferAttribute(this.colors, 3));
    this.points = new THREE.Points(pg, new THREE.PointsMaterial({ size: 0.7, vertexColors: true, map: dot(), transparent: true, depthWrite: false, opacity: 0.9 }));
    this.lines = new THREE.LineSegments(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: 0.9 }));
    this._lineCapacity(n);
    this.points.frustumCulled = this.lines.frustumCulled = false;
    this.scene.add(this.points, this.lines);
    this.camera.position.set(0, R * 0.6, R * 3.5); this.orbit.target.set(0, 0, 0);
    this.gridSize = Math.max(8, Math.ceil(4 * R / CELL)); this.cellHead = new Int32Array(this.gridSize ** 3); this.cellNext = new Int32Array(n);
    this.heat = 1;
  }

  /** Size the bond buffers for at least `count` segments (a bead split across scaffolds adds bonds). */
  _lineCapacity(count) {
    if (this.linePos && this.linePos.length >= 6 * count) return;
    this.linePos = new Float32Array(6 * count); this.lineCol = new Float32Array(6 * count);
    this.lines.geometry.dispose();
    this.lines.geometry = new THREE.BufferGeometry();
    this.lines.geometry.setAttribute('position', new THREE.BufferAttribute(this.linePos, 3)); this.lines.geometry.setAttribute('color', new THREE.BufferAttribute(this.lineCol, 3));
  }

  /** Rebuild bonds and colours from a layout snapshot. */
  setLayout({ order, counts }) {
    if (!this.n) return;
    const { beadOfBin, n } = this, bonds = [], key = new Int32Array(n).fill(-1), size = new Int32Array(n), home = this.home = new Int32Array(n).fill(-1);
    for (let s = 0, a = 0; s < counts.length; a += counts[s++]) {
      let min = n, beads = 0, last = -1;
      for (let i = a; i < a + counts[s]; i++) {
        const b = beadOfBin[order[i]];
        if (b === last) continue;
        if (last >= 0) bonds.push(last, b);
        if (b < min) min = b;
        last = b; beads++;
      }
      // a bead cut across scaffolds takes the colour of the larger one
      for (let i = a; i < a + counts[s]; i++) { const b = beadOfBin[order[i]]; if (beads > size[b]) { size[b] = beads; key[b] = beads > 1 ? min : -1; home[b] = beads >= TERRITORY_MIN && s < TERRITORIES ? s : -1; } }
    }
    this.bonds = Int32Array.from(bonds); this.nBonds = bonds.length >> 1;
    this._lineCapacity(this.nBonds);
    for (let i = 0; i < n; i++) (key[i] < 0 ? LOOSE : hueColor(key[i])).toArray(this.colors, 3 * i);
    this.points.geometry.attributes.color.needsUpdate = true;
    for (let k = 0; k < this.nBonds; k++) {
      const c = this.colors.subarray(3 * bonds[2 * k], 3 * bonds[2 * k] + 3);
      this.lineCol.set(c, 6 * k); this.lineCol.set(c, 6 * k + 3);
    }
    this.lines.geometry.attributes.color.needsUpdate = true;
    this.lines.geometry.setDrawRange(0, 2 * this.nBonds);
    this.heat = Math.max(this.heat, 0.5);
  }

  /** One relaxation step: springs along bonds and links, short-range repulsion on a hash grid, weak centring. */
  _relax() {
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

  /** Advance and render one frame; `steps` relaxation passes (0 renders only). */
  frame(steps = 2) {
    if (!this.n) return;
    if (this.heat > 0.02) { for (let s = 0; s < steps; s++) this._relax(); this.heat *= 0.997; }
    const { pos, bonds, linePos } = this;
    for (let k = 0; k < this.nBonds; k++) {
      const a = 3 * bonds[2 * k], b = 3 * bonds[2 * k + 1];
      linePos[6 * k] = pos[a]; linePos[6 * k + 1] = pos[a + 1]; linePos[6 * k + 2] = pos[a + 2]; linePos[6 * k + 3] = pos[b]; linePos[6 * k + 4] = pos[b + 1]; linePos[6 * k + 5] = pos[b + 2];
    }
    this.points.geometry.attributes.position.needsUpdate = true; this.lines.geometry.attributes.position.needsUpdate = true;
    this.orbit.update();
    this.composer.render();
  }
}

/** Soft round sprite for beads. */
function dot() {
  const c = document.createElement('canvas'); c.width = c.height = 64;
  const g = c.getContext('2d'), grad = g.createRadialGradient(32, 32, 0, 32, 32, 32);
  grad.addColorStop(0, 'rgba(255,255,255,1)'); grad.addColorStop(0.35, 'rgba(255,255,255,0.75)'); grad.addColorStop(1, 'rgba(255,255,255,0)');
  g.fillStyle = grad; g.fillRect(0, 0, 64, 64);
  return new THREE.CanvasTexture(c);
}
