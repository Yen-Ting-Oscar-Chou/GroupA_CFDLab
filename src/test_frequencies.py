import numpy as np
import matplotlib.pyplot as plt
import matplotlib

# Load the data
data = np.loadtxt('fft_frequencies_output.csv', delimiter=',')

# Plot the data
plt.imshow(data, extent=[0, data.shape[1], 0, data.shape[0]], aspect='auto', origin='lower',
           norm = matplotlib.colors.SymLogNorm(linthresh = 0.001))
plt.colorbar(label='Frequency Magnitude')
plt.xlabel('kx')
plt.ylabel('ky')
plt.title('Rayleigh Benard 2D FFT Frequencies')
plt.show()