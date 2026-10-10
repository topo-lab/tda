// Writes exp_draws.json: the values inputs.mjs takes from V8's Math, computed on this
// Node. Run it with the Node that recorded the oracle (Node 24 for the current
// file), and only when GENERATOR_VERSION changes; the tests read the file on
// every Node (see ../frozen_math/f64.mjs). It checks that the frozen file
// gives back exactly the inputs this Node generates.
import { sameBits } from '../frozen_math/f64.mjs';
import { draws, landscapeCases, landscapeErrorCases } from './inputs.mjs';

draws.goLive();
const live = [landscapeCases(), landscapeErrorCases()];
draws.write('Values of inputs.mjs computed with V8 Math on the Node named here; see ../frozen_math/f64.mjs.');
const again = [landscapeCases(), landscapeErrorCases()];
if (!sameBits(live, again)) throw new Error('the frozen values do not give back the live inputs');
console.log('wrote exp_draws.json on Node', process.version);
