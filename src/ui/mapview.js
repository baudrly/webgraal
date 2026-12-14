import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

export const RAMP = ['#1b1638', '#56288a', '#c2347a', '#ff7a45', '#ffe9a8'];

const VERT = `
uniform sampler2D map; uniform float scale, relief;
varying vec2 vUv; varying vec3 vPos;
float tone(float v) { return clamp(log(1.0 + 12.0 * v / scale) / log(25.0), 0.0, 1.0); }
void main() {
  vUv = vec2(uv.x, 1.0 - uv.y);
  vec3 p = position;
  p.z += relief * 0.22 * tone(texture2D(map, vUv).r);
  vPos = (modelMatrix * vec4(p, 1.0)).xyz;
  gl_Position = projectionMatrix * viewMatrix * vec4(vPos, 1.0);
}`;
const FRAG = `
uniform sampler2D map; uniform float scale, relief; uniform vec3 ramp[5];
varying vec2 vUv; varying vec3 vPos;
float tone(float v) { return clamp(log(1.0 + 12.0 * v / scale) / log(25.0), 0.0, 1.0); }
void main() {
  float t = tone(texture2D(map, vUv).r) * 4.0;
  int k = int(min(floor(t), 3.0));
  vec3 c = mix(ramp[k], ramp[k + 1], t - float(k));
  if (relief > 0.0) {
    vec3 n = normalize(cross(dFdx(vPos), dFdy(vPos)));
    c *= 0.55 + 0.6 * abs(dot(n, normalize(vec3(0.4, 1.0, 0.3))));
  }
  gl_FragColor = vec4(c, 1.0);
  #include <colorspace_fragment>
}`;

/**
 * The contact map: a float raster from the engine, tone-mapped on the GPU. Flat mode pans and zooms in display-bin
 * coordinates and asks for sharper rasters through onView; relief mode extrudes the same raster into a terrain.
 */
export class MapView {
  constructor(host, overlay, { onView, onHover }) {
    Object.assign(this, { host, overlay, onView, onHover, n: 1, mode: 'flat', counts: null });
    this.view = { x0: 0, x1: 1, y0: 0, y1: 1 }; this.tex = { x0: 0, x1: 1, y0: 0, y1: 1 };
    this.renderer = new THREE.WebGLRenderer({ antialias: true });
    this.renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
    host.prepend(this.renderer.domElement);
    this.scene = new THREE.Scene(); this.scene.background = new THREE.Color(RAMP[0]);
    this.ortho = new THREE.OrthographicCamera(0, 1, 0, -1, -1, 1);
    this.persp = new THREE.PerspectiveCamera(38, 1, 0.01, 20); this.persp.position.set(0.75, 0.85, 1.05);
    this.orbit = new OrbitControls(this.persp, this.renderer.domElement);
    Object.assign(this.orbit, { enabled: false, enableDamping: true, maxPolarAngle: 1.45, minDistance: 0.4, maxDistance: 4 });
    this.orbit.addEventListener('change', () => this.draw());
    this.texture = new THREE.DataTexture(new Float32Array(4), 2, 2, THREE.RedFormat, THREE.FloatType);
    this.material = new THREE.ShaderMaterial({
      vertexShader: VERT, fragmentShader: FRAG, side: THREE.DoubleSide,
      uniforms: { map: { value: this.texture }, scale: { value: 1 }, relief: { value: 0 }, ramp: { value: RAMP.map((c) => new THREE.Color(c)) } },
    });
    this.mesh = new THREE.Mesh(new THREE.PlaneGeometry(1, 1, 255, 255), this.material);
    this.scene.add(this.mesh);
    this._bind();
    new ResizeObserver(() => this.resize()).observe(host);
    this.resize();
  }

  _bind() {
    const el = this.renderer.domElement, toBin = (e) => {
      const r = el.getBoundingClientRect(), v = this.view;
      return [v.x0 + (e.clientX - r.left) / r.width * (v.x1 - v.x0), v.y0 + (e.clientY - r.top) / r.height * (v.y1 - v.y0)];
    };
    let drag = null;
    el.addEventListener('wheel', (e) => {
      if (this.mode !== 'flat') return;
      e.preventDefault();
      const [bx, by] = toBin(e), v = this.view, k = Math.max(Math.exp(e.deltaY * 0.0015), 8 / (v.x1 - v.x0));
      this.setView(bx + (v.x0 - bx) * k, bx + (v.x1 - bx) * k, by + (v.y0 - by) * k, by + (v.y1 - by) * k);
    }, { passive: false });
    el.addEventListener('pointerdown', (e) => { if (this.mode === 'flat') { drag = { p: toBin(e), v: { ...this.view } }; el.setPointerCapture(e.pointerId); } });
    el.addEventListener('pointermove', (e) => {
      if (this.mode !== 'flat') return;
      if (drag) {
        const r = el.getBoundingClientRect(), v = drag.v, w = v.x1 - v.x0;
        const dx = (e.clientX - r.left) / r.width * w + v.x0 - drag.p[0], dy = (e.clientY - r.top) / r.height * w + v.y0 - drag.p[1];
        this.setView(v.x0 - dx, v.x1 - dx, v.y0 - dy, v.y1 - dy);
      } else this.onHover(...toBin(e), e);
    });
    el.addEventListener('pointerup', () => { drag = null; });
    el.addEventListener('pointerleave', () => this.onHover(-1, -1));
    el.addEventListener('dblclick', () => this.reset());
  }

  reset() { this.setView(0, this.n, 0, this.n); }

  /** Set the window in display bins, keeping it square and inside the matrix. */
  setView(x0, x1, y0, y1) {
    const w = Math.min(this.n, x1 - x0), clampViewport = (a) => Math.min(Math.max(a, 0), this.n - w);
    x0 = clampViewport(x0); y0 = clampViewport(y0);
    this.view = { x0, x1: x0 + w, y0, y1: y0 + w };
    this.draw(); this.onView();
  }

  setSize(n) { this.n = n; this.view = { x0: 0, x1: n, y0: 0, y1: n }; }

  setMode(mode) {
    this.mode = mode;
    this.orbit.enabled = mode === 'relief';
    this.material.uniforms.relief.value = mode === 'relief' ? 1 : 0;
    this.host.dataset.mode = mode;
    if (mode === 'relief') { this.mesh.rotation.x = -Math.PI / 2; this.mesh.position.set(0, 0, 0); this.mesh.scale.set(1, 1, 1); }
    else this.mesh.rotation.x = 0;
    this.draw(); this.onView();
  }

  /** New raster from the engine, covering display bins [x0, x1) × [y0, y1). */
  setData({ data, size, scale, x0, x1, y0, y1 }) {
    this.texture.dispose();
    this.texture = new THREE.DataTexture(data, size, size, THREE.RedFormat, THREE.FloatType);
    this.texture.needsUpdate = true;
    this.material.uniforms.map.value = this.texture; this.material.uniforms.scale.value = scale;
    this.tex = { x0, x1, y0, y1 };
    this.draw();
  }

  setLayout(counts) { this.counts = counts; this.draw(); }

  resize() {
    const s = Math.max(64, Math.min(this.host.clientWidth, this.host.clientHeight));
    this.renderer.setSize(s, s);
    this.overlay.width = this.overlay.height = s * Math.min(devicePixelRatio, 2);
    this.overlay.style.width = this.overlay.style.height = `${s}px`;
    this.draw();
  }

  /** Raster resolution worth requesting for the current canvas. */
  get pixels() { return this.mode === 'relief' ? 256 : Math.min(1024, 2 ** Math.ceil(Math.log2(this.renderer.domElement.width))); }

  draw() {
    const g = this.overlay.getContext('2d'), s = this.overlay.width;
    g.clearRect(0, 0, s, s);
    if (this.mode === 'relief') { this.orbit.update(); this.renderer.render(this.scene, this.persp); return; }
    const v = this.view, t = this.tex;
    Object.assign(this.ortho, { left: v.x0, right: v.x1, top: -v.y0, bottom: -v.y1 }); this.ortho.updateProjectionMatrix();
    this.mesh.position.set((t.x0 + t.x1) / 2, -(t.y0 + t.y1) / 2, 0); this.mesh.scale.set(t.x1 - t.x0, t.y1 - t.y0, 1);
    this.renderer.render(this.scene, this.ortho);
    if (!this.counts) return;
    // scaffold boundaries: only those wide enough on screen to be worth a line
    const k = s / (v.x1 - v.x0);
    g.strokeStyle = 'rgba(237,233,255,0.34)'; g.lineWidth = Math.max(1, s / 900);
    g.beginPath();
    for (let i = 0, c = 0, end = Math.max(v.x1, v.y1); i < this.counts.length && c < end; c += this.counts[i++]) {
      if (this.counts[i] * k < 6) continue;
      const c1 = c + this.counts[i], a = Math.max(0, (c - v.x0) * k), b = Math.min(s, (c1 - v.x0) * k), p = Math.max(0, (c - v.y0) * k), q = Math.min(s, (c1 - v.y0) * k);
      if (b > a && q > p) g.rect(a, p, b - a, q - p);
    }
    g.stroke();
  }
}
