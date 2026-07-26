import wave
import numpy as np
import matplotlib.pyplot as plt
file = wave.open('yamaha.wav')
#print(file,"\n no. of channels: ",file.getnchannels())
#print("sampling frequency: ",file.getframerate())
#print("sample width: ",file.getsampwidth())
#print("frames: ",file.getnframes())
s_rate = file.getframerate()
n_frames = file.getnframes()
data = file.readframes(-1)

w_data = np.frombuffer(data,np.int16)
#print(w_data)
#reshaping np array
w_data.shape = -1,2
#print(w_data)
w_data = w_data.T #rows
#generating time sequence
sample_time=(n_frames/float(s_rate))
duration = 1/float(s_rate)
t_seq = np.arange(0,sample_time,duration)
#plt.plot(t_seq,w_data[1])
#plt.show()
print('''   In this python example program an acoustic signal, \n
      a piece of piano music recorded into a .wav file is \n
      plotted in time domain followed by the spectrogram of the \n
      sound wave. The frequencies of the tune or the pitch are identified \n
      with the brighter yellow columns present in the spectrum.''')

from scipy.io import wavfile

 

# Read the wav file (mono)

#samplingFrequency, signalData = wavfile.read('yama.wav')
print("sampling frequency: ", s_rate)
 

# Plot the signal read from wav file

plt.subplot(211)

plt.title('Spectrogram of the C note')

 

plt.plot(w_data[0]) #mono

plt.xlabel('Sample')

plt.ylabel('Amplitude')

 

plt.subplot(212)

plt.specgram(w_data[1],Fs=s_rate)

plt.xlabel('Time')

plt.ylabel('Frequency')

 

plt.show()
