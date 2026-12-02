# Blink 1920 HDMI 1.1.4.122 SDK
import os
import numpy
import ctypes
from ctypes import *
from scipy import misc
from time import sleep

import cv2 # For image handling
from screeninfo import get_monitors # Get info about computer monitor

# Load the DLL
# Blink_C_wrapper.dll, HdmiDisplay.dll, ImageGen.dll, freeglut.dll and glew64.dll
# should all be located in the same directory as the program referencing the
# library
cdll.LoadLibrary("C:\\Program Files\\Meadowlark Optics\\Blink 1920 HDMI\\SDK\\Blink_C_wrapper")
slm_lib = CDLL("Blink_C_wrapper")

cdll.LoadLibrary("C:\\Program Files\\Meadowlark Optics\\Blink 1920 HDMI\\SDK\\ImageGen")
image_lib = CDLL("ImageGen")

# Call the constructor
slm_lib.Create_SDK()
print ("Blink SDK was successfully constructed")

''' The following two lines illustrate how to load a LUT file'''
''' This is loading the linear LUT, a generic LUT that linear maps input to output voltages '''
''' You should load your custom LUT which will be name slmxxxx_atyyyy.lut where the x's are the SLM serial number and the y's are the wavelength the LUT was calibrated at'''

#slm_lib.Load_lut(0, "C:\Program Files\Meadowlark Optics\Blink 1920 HDMI\LUT Files\19x12_10bit_linearVoltage.lut") # These lines only need to be run once to store the LUT to nonvolatile memory. 
#slm_lib.Store_lut(0)                                                                                           # They can be uncommented and run again if you want to switch the LUT stored in the controllers

# Indicate that our images are RGB
RGB = c_uint(1);
is_eight_bit_image = c_uint(0)

# Use SDK to get SLM information
height = c_uint(slm_lib.Get_Height())
width = c_uint(slm_lib.Get_Width())
depth = c_uint(slm_lib.Get_Depth(0))
if RGB.value == 0:
    bytesPerPixel = 1 # Grayscale
else:
    bytesPerPixel = 4 # RGBA

center_x = c_uint(width.value//2)
center_y = c_uint(height.value//2)
period = c_uint(128)
increasing = c_uint(0)
horizontal = c_uint(0)
channel = c_uint(slm_lib.GetChannel(0)) # Red channel

# Create and empty vector to hold values for an SLM image
ImageOne = numpy.empty([width.value*height.value*bytesPerPixel], numpy.uint8, 'C') 
ImageTwo = numpy.empty([width.value*height.value*bytesPerPixel], numpy.uint8, 'C') 

# Create a blank vector to hold the wavefront correction
WFC = numpy.empty([width.value*height.value*bytesPerPixel], numpy.uint8, 'C') 

image_lib.Generate_Grating(ImageOne.ctypes.data_as(POINTER(c_ubyte)), WFC.ctypes.data_as(POINTER(c_ubyte)), width, height, depth, period, increasing, horizontal, RGB, channel)
VortexCharge = 3
image_lib.Generate_LG(ImageTwo.ctypes.data_as(POINTER(c_ubyte)), WFC.ctypes.data_as(POINTER(c_ubyte)), width.value, height.value, depth.value, VortexCharge, center_x.value, center_y.value, 0, RGB, channel)

ImageOneReshaped = ImageOne.reshape(height.value, width.value, bytesPerPixel) # Reshape arrays and reorder columns for BGRA for cv2 image writing
ImageOneReshaped = ImageOneReshaped[:, :, [2, 1, 0, 3]]
ImageTwoReshaped = ImageTwo.reshape(height.value, width.value, bytesPerPixel)
ImageTwoReshaped = ImageTwoReshaped[:, :, [2, 1, 0, 3]]

# Demonstration for writing ImageGen images to .bmp files
if RGB.value == 0: # Grayscale image
    image_gray = ImageOne.reshape((height.value, width.value))
    if increasing.value == 0:
        cv2.imwrite('grating_grayscale_image_decreasing.bmp', image_gray)
    else:
        cv2.imwrite('grating_grayscale_image_increasing.bmp', image_gray)
else:
    image_rgba = ImageOne.reshape((height.value, width.value, bytesPerPixel))
    image_bgra = image_rgba[:, :, [2, 1, 0, 3]]  # Convert RGBA to BGRA for cv2 image writing
    if increasing.value == 0:
        cv2.imwrite('grating_rgb_image_decreasing.bmp', image_bgra)
    else:
        cv2.imwrite('grating_rgb_image_increasing.bmp', image_bgra)

monitor = get_monitors()[0] # Get handle to primary computer monitor

monitor_width = monitor.width 

# This section is for reading from successive images in a folder
"""
# Loop for displaying images to SLM, places images on top of each other successively then delete
for i in range(0,256):
    image_path = fr"C:\Program Files\Meadowlark Optics\Blink Plus\Image Files\1920\19x12 Solids\Image{i:03}.bmp" # Will read Image000 to Image255, formatting to pad front with 0s
    image = cv2.imread(image_path) 
    if image is None:
        print("Error: Could not open or find the image.")
    else:
        # Create window with no title bar and move the window to be next to primary computer monitor
        cv2.namedWindow("Image Window", cv2.WINDOW_NORMAL)
        cv2.moveWindow("Image Window", monitor_width, 0)

        # Make the window fullscreen
        cv2.setWindowProperty("Image Window", cv2.WND_PROP_FULLSCREEN, cv2.WINDOW_FULLSCREEN)
        
        # Display image
        cv2.imshow("Image Window", image)
        
        cv2.waitKey(25) # Display image for 25 milliseconds
"""      
# This section is for alternating between two ImageGen image arrays
images = [ImageOneReshaped, ImageTwoReshaped]
for i in range(10):
    # Create window with no title bar and move the window to be next to primary computer monitor
    cv2.namedWindow("Image Window", cv2.WINDOW_NORMAL)
    cv2.moveWindow("Image Window", monitor_width, 0)

    # Make the window fullscreen
    cv2.setWindowProperty("Image Window", cv2.WND_PROP_FULLSCREEN, cv2.WINDOW_FULLSCREEN)
    
    # Display image
    cv2.imshow("Image Window", images[i % 2])
    
    cv2.waitKey(1000) # Display image for 1000 milliseconds

    slm_lib.Get_SLMTemp.restype = c_double # Reading temperature after each iteration to 3 decimal places
    temp = slm_lib.Get_SLMTemp(0)
    print(f"SLM temperature after iteration {i}: {round(temp, 3)}")

print("Completed writing images")
cv2.waitKey(100) # Display final image for 100 milliseconds then delete all previously displayed images
cv2.destroyAllWindows()

slm_lib.Delete_SDK()
