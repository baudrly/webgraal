import * as THREE from 'three';

// Cross sections follow a parallel-transport frame, avoiding flips at vertical tangents.
const SIDES = 8, STEPS = 4, TAU = 2 * Math.PI;
const cos = Array.from({ length: SIDES }, (_, i) => Math.cos(TAU * i / SIDES));
const sin = Array.from({ length: SIDES }, (_, i) => Math.sin(TAU * i / SIDES));

// View-space studio lighting keeps highlights readable as the viewer turns a strand.
function enamel() {
  return new THREE.ShaderMaterial({
    vertexColors: true,
    uniforms: { center: { value: 0 }, depth: { value: 1 } },
    vertexShader: `
      varying vec3 tint, N, eye;
      void main() {
        vec4 p = vec4(position, 1.);
        tint = color;
        #ifdef USE_INSTANCING
          p = instanceMatrix * p;
          #ifdef USE_INSTANCING_COLOR
            tint = instanceColor;
          #endif
        #endif
        vec4 view = modelViewMatrix * p;
        N = normalMatrix * normal;
        eye = -view.xyz;
        gl_Position = projectionMatrix * view;
      }`,
    fragmentShader: `
      varying vec3 tint, N, eye;
      uniform float center, depth;
      void main() {
        vec3 n = normalize(N), v = normalize(eye);
        vec3 key = normalize(vec3(-.46,.77,.55));
        float diffuse = max(0., .42 + .58 * dot(key,n));
        float rim = pow(1. - max(0.,dot(v,n)), 2.5);
        float sheen = pow(max(0.,dot(n,normalize(key+v))), 30.);
        float back = pow(max(0.,dot(n,normalize(vec3(.6,.7,-.35)))),3.);
        float farSide = smoothstep(-.72,1.2,(eye.z-center)/depth);
        vec3 light = tint * (.22 + 1.12 * diffuse * diffuse)
                   + vec3(.95,.98,1.) * (.46 * sheen + .13 * rim)
                   + vec3(.22,.34,.55) * back;
        gl_FragColor = vec4(mix(light,vec3(.014,.012,.06),.72 * farSide),1.);
        #include <colorspace_fragment>
      }`,
  });
}

/** One indexed mesh for all curved strands and one instanced mesh for their rounded tips. */
export class Strands {
  constructor(scene) {
    this.material = enamel();
    this.tubes = new THREE.Mesh(new THREE.BufferGeometry(), this.material);
    this.tubes.frustumCulled = false;
    scene.add(this.tubes);
    this.scene = scene;
    this.a = new THREE.Vector3(); this.b = new THREE.Vector3(); this.c = new THREE.Vector3();
    this.x = new THREE.Vector3(); this.y = new THREE.Vector3(); this.t = new THREE.Vector3();
    this.matrix = new THREE.Matrix4();
  }

  reserve(n) {
    if (this.capacity >= n) return;
    this.capacity = n;
    // At most n paths, each needs one initial ring plus STEPS rings per control point.
    const rings = n * (STEPS + 1), g = new THREE.BufferGeometry();
    for (const attr of ['position', 'normal', 'color']) {
      g.setAttribute(attr, new THREE.BufferAttribute(new Float32Array(rings * SIDES * 3), 3).setUsage(THREE.DynamicDrawUsage));
    }
    g.setIndex(new THREE.BufferAttribute(new Uint32Array(n * STEPS * SIDES * 6), 1));
    this.tubes.geometry.dispose();
    this.tubes.geometry = g;
    if (this.tips) {
      this.scene.remove(this.tips);
      this.tips.geometry.dispose();
      this.tips.dispose();
    }
    this.tips = new THREE.InstancedMesh(new THREE.SphereGeometry(1, 12, 8), this.material, n);
    this.tips.frustumCulled = false;
    this.scene.add(this.tips);
  }

  /** Rebuild only the topology and colour buffers when the layout changes. */
  setPaths(paths) {
    this.paths = paths;
    this.reserve(paths.reduce((sum, p) => sum + p.ids.length, 0));
    const g = this.tubes.geometry, indices = g.index.array, colors = g.attributes.color.array;
    let vertex = 0, index = 0, tips = 0;
    for (const { ids, closed, color } of paths) {
      const count = ids.length;
      if (!closed) {
        this.tips.setColorAt(tips++, color);
        if (count > 1) this.tips.setColorAt(tips++, color);
      }
      if (count === 1) continue;
      const first = vertex, rings = count * STEPS + (closed ? 0 : 1);
      for (let i = 0; i < rings; i++, vertex += SIDES) {
        const tone = closed ? .92 + .18 * Math.sin(TAU * i / rings) : .72 + .48 * i / (rings - 1);
        for (let j = 0; j < SIDES; j++) {
          const a = vertex + j, b = vertex + (j + 1) % SIDES;
          colors[3*a] = color.r * tone; colors[3*a+1] = color.g * tone; colors[3*a+2] = color.b * tone;
          if (i === rings - 1 && !closed) continue;
          const next = i === rings - 1 ? first : vertex + SIDES;
          const c = next + j, d = next + (j + 1) % SIDES;
          indices[index++] = a; indices[index++] = b; indices[index++] = c;
          indices[index++] = c; indices[index++] = b; indices[index++] = d;
        }
      }
    }
    this.tips.count = tips;
    if (tips) this.tips.instanceColor.needsUpdate = true;
    g.index.needsUpdate = g.attributes.color.needsUpdate = true;
    g.setDrawRange(0, index);
  }

  update(pos, radius) {
    const { a, b, c, t, x, y, matrix, tips } = this;
    const attrs = this.tubes.geometry.attributes, vertices = attrs.position.array, normals = attrs.normal.array;
    let offset = 0, tip = 0, index = 0;
    for (const { ids, closed } of this.paths) {
      const n = ids.length;
      if (!closed) {
        const size = radius * (n === 1 ? 1.48 : 1.08);
        matrix.makeScale(size, size, size);
        tips.setMatrixAt(tip++, matrix.setPosition(a.fromArray(pos, ids[0] * 3)));
        if (n === 1) continue;
        tips.setMatrixAt(tip++, matrix.setPosition(a.fromArray(pos, ids[n - 1] * 3)));
      }
      const first = offset / 3;
      // Quadratic B-spline spans meet at bond midpoints, with coincident end controls for open tips.
      for (let i = 0; i < n; i++) {
        b.fromArray(pos, 3 * ids[i]);
        a.fromArray(pos, 3 * ids[i ? i - 1 : closed ? n - 1 : 0]).lerp(b, .5);
        c.fromArray(pos, 3 * ids[i + 1 < n ? i + 1 : closed ? 0 : n - 1]).lerp(b, .5);
        for (let k = 0; k < STEPS + +(!closed && i === n - 1); k++) {
          const u = k / STEPS, v = 1 - u;
          t.set(v*(b.x-a.x)+u*(c.x-b.x), v*(b.y-a.y)+u*(c.y-b.y), v*(b.z-a.z)+u*(c.z-b.z));
          if (t.lengthSq() < 1e-10) t.subVectors(c, a);
          if (t.lengthSq() < 1e-10) t.subVectors(b, a);
          t.normalize();
          if ((!i && !k) || Math.abs(x.dot(t)) > .999) {
            if (Math.abs(t.x) < .8) x.set(1,0,0); else x.set(0,1,0);
          }
          y.crossVectors(t, x).normalize();
          x.crossVectors(y, t);
          const px = v*v*a.x+2*u*v*b.x+u*u*c.x, py = v*v*a.y+2*u*v*b.y+u*u*c.y, pz = v*v*a.z+2*u*v*b.z+u*u*c.z;
          for (let j = 0; j < SIDES; j++) {
            const nx = cos[j]*x.x+sin[j]*y.x, ny = cos[j]*x.y+sin[j]*y.y, nz = cos[j]*x.z+sin[j]*y.z;
            normals[offset] = nx; vertices[offset++] = px + radius * nx;
            normals[offset] = ny; vertices[offset++] = py + radius * ny;
            normals[offset] = nz; vertices[offset++] = pz + radius * nz;
          }
        }
      }
      index += n * STEPS * SIDES * 6;
      if (closed) {
        // The returning frame can be rotated around the tangent. Connect to the closest
        // side on the first ring so the closing span never twists through the centre.
        let shift = 0, best = -Infinity;
        for (let j = 0; j < SIDES; j++) {
          const p = (first + j) * 3, dot = x.x * normals[p] + x.y * normals[p+1] + x.z * normals[p+2];
          if (dot > best) { best = dot; shift = j; }
        }
        const buffer = this.tubes.geometry.index;
        for (let j = 0; j < SIDES; j++) {
          const k = index - (SIDES - j) * 6;
          buffer.array[k+2] = buffer.array[k+3] = first + (j + shift) % SIDES;
          buffer.array[k+5] = first + (j + shift + 1) % SIDES;
        }
        buffer.needsUpdate = true;
      }
    }
    tips.instanceMatrix.needsUpdate = attrs.position.needsUpdate = attrs.normal.needsUpdate = true;
  }
}
