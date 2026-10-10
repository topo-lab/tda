// Writes frozen.json: the values inputs.mjs takes from V8's Math, computed on this
// Node. Run it with the Node that recorded the oracle (Node 24 for the current
// file), and only when GENERATOR_VERSION changes; the tests read the file on
// every Node (see ../frozen_math/f64.mjs). It checks that the frozen file
// gives back exactly the inputs this Node generates.
import { sameBits } from '../frozen_math/f64.mjs';
import { frozen, alphaCases, delaunayCechCases } from './inputs.mjs';

frozen.goLive();
const live = [alphaCases(), delaunayCechCases()];
frozen.write('Values of inputs.mjs computed with V8 Math on the Node named here; see ../frozen_math/f64.mjs.');
const again = [alphaCases(), delaunayCechCases()];
if (!sameBits(live, again)) throw new Error('the frozen values do not give back the live inputs');
console.log('wrote frozen.json on Node', process.version);
