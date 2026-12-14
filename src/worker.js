import { Engine } from './core/engine.js';
import { browserEnv } from './ui/env.js';

/* global __BASE__ */
// Workers exchange structured clones only locally. File objects keep their backing storage.
const post = (msg, transfer) => self.postMessage(msg, transfer ?? []);
const engine = new Engine(post, browserEnv(30, self.__BASE__));

engine.on_fork = () => {
  const { ds, files, loaded, evidence, trust, params, nextId, sweep, fine, lay } = engine;
  post({ type: 'fork', data: { ds, files, loaded, evidence, trust, params, nextId, sweep, fine, layout: lay.snapshot() } });
};

engine.on_clone = ({ data, seed }) => {
  const { ds, layout, sweep, ...state } = data;
  Object.assign(engine, state);
  engine.params.seed = seed;
  engine._setData(ds);
  engine.lay.restore(layout);
  engine.sweep = sweep;
  engine._refit();
  engine.trace = [];
  engine._trace();
};

engine.on_refresh = () => {
  engine.layoutDirty = true;
  const { m, v, H, alpha, raw, curve } = engine.model;
  post({ type: 'model', m, v, H, alpha, raw, curve });
  engine._stats(true);
};

self.onmessage = (e) => engine.handle(e.data);
