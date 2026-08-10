#sound wave fourier decomposition?
import numpy as np 
import matplotlib.pyplot as plt
time = np.arange(0,70,0.25)
signal_amplitude = np.sin(time)
plt.subplot(2,1,1)
plt.plot(time,signal_amplitude,'b-')
plt.xlabel('time')
plt.ylabel('amplitude')

plt.subplot(2,1,2)
plt.magnitude_spectrum(signal_amplitude,Fs=4)
plt.show()
