import numpy as np
import cripser

image = np.ones((7, 7), dtype=np.float64)
image[1:6, 1:6] = 0.0
image[2:5, 2:5] = 1.0

ph = cripser.compute_ph(image, maxdim=1)
print("cripser result:")
print(ph[:, :3])
