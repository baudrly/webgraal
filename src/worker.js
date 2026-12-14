import { Engine } from './core/engine.js';
import { browserEnv } from './ui/env.js';

/* global __BASE__ */
// __BASE__ (the page address) is prepended by the page when it builds this worker from the embedded source
const engine = new Engine((msg, transfer) => self.postMessage(msg, transfer ?? []), browserEnv(30, self.__BASE__));
self.onmessage = (e) => engine.handle(e.data);
