/**
 * The README's `TOO_LARGE` recipe, typed: narrow an `unknown` catch value to
 * `CapacityError` by `code`, read `details`, shrink and retry without
 * `load()`. `limited` is the package's module with a 64 MiB memory maximum
 * (made by the runner), so a 4,096-point Rips call does not fit.
 */
import { isLoaded, load, ripsPersistence, unload, type CapacityDetails, type CapacityError, type PointCloud, type RipsPersistence } from '@topolab/tda-wasm';
import { expect } from './expect.js';

export function isTooLarge(e: unknown): e is CapacityError {
  return e instanceof RangeError && (e as Partial<CapacityError>).code === 'TOO_LARGE';
}

/** Rips persistence of `cloud`, halving the cloud until it fits. Returns the diagram and the refusals met. */
export function ripsThatFits(cloud: PointCloud): { diagram: RipsPersistence; refusals: CapacityDetails[] } {
  const refusals: CapacityDetails[] = [];
  let coords = cloud.coords;
  for (;;) {
    try {
      return { diagram: ripsPersistence({ coords, d: cloud.d }, { maxDim: 1 }), refusals };
    } catch (e) {
      if (!isTooLarge(e)) throw e;
      // Narrowed: code and details are typed, with no cast.
      const code: 'TOO_LARGE' = e.code;
      const { function: fn, phase, requestedBytes, limitBytes, declaredMaxBytes, estimatedMaxInput, estimateUnit, input } = e.details;
      expect(code === 'TOO_LARGE' && typeof fn === 'string' && typeof phase === 'string', 'TOO_LARGE carries function and phase');
      expect(requestedBytes > 0 && limitBytes > 0 && declaredMaxBytes >= limitBytes, 'TOO_LARGE byte counts');
      const est: number | undefined = estimatedMaxInput;
      const unit: string | undefined = estimateUnit;
      expect(est === undefined || (est >= 0 && typeof unit === 'string'), 'the estimate comes with its unit');
      expect(Object.keys(input).length > 0, 'TOO_LARGE names the input sizes');
      refusals.push(e.details);
      const points = coords.length / cloud.d;
      expect(points > 1, 'a single point always fits');
      coords = coords.subarray(0, Math.floor(points / 2) * cloud.d);
    }
  }
}

export async function useTooLarge(limited: Uint8Array): Promise<void> {
  unload();
  await load(limited);
  const big: PointCloud = { coords: new Float64Array(4096 * 3), d: 3 };
  for (let i = 0; i < big.coords.length; i++) big.coords[i] = (i * 7919) % 1000 / 1000;
  const { diagram, refusals } = ripsThatFits(big);
  expect(refusals.length >= 1, 'the 64 MiB module refuses 4,096 points');
  expect(refusals[0]!.limitBytes === 64 * 1024 * 1024, `limitBytes ${refusals[0]!.limitBytes}`);
  expect(isLoaded(), 'the module stays loaded after TOO_LARGE');
  expect((diagram.pairs[0]?.length ?? 0) > 0, 'a smaller cloud is answered without load()');
  unload();
}
