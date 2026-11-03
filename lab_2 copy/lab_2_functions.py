## Defining functions ##

from astropy.io import fits
import matplotlib.pyplot as plt
from matplotlib import ticker
import glob
import numpy as np

def real_cts(m):
    '''
    A function that takes in an array of counts from the QHY 163 CMOS and corrects the counts from 12 bits to 16 bits

    Parameters
    ----------
    m: array
        image from CMOS sensor

    Returns
    -------
    (m/16)+1: array
        corrected image from CMOS sensor
    '''
    return (m/16) + 1

def img_average(array):
    '''
    A function that takes multiple arrays of counts from a CMOS sensor and returns the mean value array of the counts
    
    Parameters
    ----------
    array: array
        image from CMOS sensor

    Returns
    -------
    int_mean: int
        the mean value as an interger of the counts of every CMOS image
    '''
    mean = np.mean(array,axis=0)
    int_mean = np.asarray(mean,dtype=int)
    return int_mean

def openfit(data):
    '''
    A function that opens and retrieves data from a .fits file.

    Parameters
    ----------
    data: str
        The location of your .fits file in your directory.

    Returns
    --------
    flower: array
        An array of the counts received on the CMOS sensor from the .fits file.
    '''
    grass = fits.open(data)
    bud = real_cts(grass[0].data)
    flower = np.asarray(bud, dtype=int)
    return flower

def dataavg(data, slice=0):
    '''
    A function that takes in multiple .fits files and averages over them to output one mean array of the counts.

    Parameters:
    -----------
    data_array: str
        The location of the fits files to be averaged (in the format of 'lab_2/jaden_data/vega_1-00**.fit')
    slice: int
        Integer value of slices you want to take out of the array to analyze. It is default set to zero (i.e. all data in data_array is used). Good to use to 
        save memory if you have a lot of .fits files

    Returns:
    --------
    averages: 2d array
        array containing the mean value of each pixel across the fits files of every CMOS image.
    '''
    import glob
    if slice != 0:
        x = sorted(glob.glob(str(data)))
        data_array = x[::(int(slice))]
    else:
        data_array = sorted(glob.glob(str(data)))
        
    data_length = len(data_array)
    total_dataarray = np.zeros([data_length, 3522, 4656])
    
    arrays = {}
    for i in range(data_length):
        space = fits.open(data_array[i])
        water = real_cts(space[0].data)
        fog = np.asarray(water,dtype=int) #converts array from np.float64 to int
        name = f"fog_{i}"
        arrays[name] = fog

    empty = []
    averages = np.zeros([3522,4656])
    l = 0
    for i in range(3522):
        #print('picked i')
        for j in range(4656):
            #print('picked position')
            for k in arrays:
                while l < 11:
                    empty.append(arrays[str(k)][i,j])
                    l += 1
                    #print(l)
            averages[i,j] = np.average(empty)
            empty.clear()
            #print('averaged')
            l=0

    return averages

def ranerr(bias1, bias2):
    '''
    A function that takes two bias images and returns the random error of the CMOS.

    Parameters
    ----------
    bias1, bias2: str
        location in your directory of where your .fits files are stored.

    Returns
    -------
    dif_img: array
        image of the difference between the two given bias images, aka the random noise.
    '''
    one = fits.open(str(bias1))
    fire = real_cts(one[0].data)
    two = fits.open(str(bias2))
    earth = real_cts(two[0].data)
    
    dif_img = np.zeros([3522, 4656])
    for i in range(3522):
        for j in range(4656):
            diff = fire[i,j] - earth[i,j]
            dif_img[i,j] += diff
    return dif_img      

def readnoise(diff):
    '''
    A function that takes a difference image array as an input and outputs a read noise value.

    Parameters
    ----------
    diff: array
        Array of values of difference image calculated by ranerr function.

    Returns
    ----------
    sigmaread: int
        The uncertainty in the values of the CMOS sensor pixels due to random noise.
    '''
    sigmaread = np.zeros([3522, 4656])
    sqrt2 = float(np.sqrt(2))
    for i in range(3522):
        for j in range(4656):
            newsig = diff[i,j]/sqrt2
            sigmaread[i,j] += newsig
    return sigmaread

def normie(data, bias):
    '''
    A function that takes a telight flat image and a bias image of the CMOS and returns a normalized twilight flat

    Parameters
    ----------
    data: array
        Array of count values of twilight flat.
    bias: array
        Array of count values of bias image.

    Returns
    -------
    z: array
        Array of count values of normalized twilight flat.
    '''
    denom = []
    median_bias = np.median(bias)
    for i in range(len(data)):
        for j in range(len(data)):
            newdiff = data[i,j] - median_bias #calculates data at pixel minus average bias
            denom.append(newdiff)
    med_denom = np.median(denom)
    z = (np.zeros([len(data),len(data)]))
    for p in range(len(data)):
        for q in range(len(data)):
            ball = data[p,q]
            square = bias[p,q]
            newz = (ball - square)/(med_denom) #normalization equation
            z[p,q] += newz
    return z


    '''
    A function that takes in a twilight flat image and a bias image and returns an image of the flat with the bias values removed.

    Parameters
    ----------
    data: array
        Array of count values of twilight flat.
    bias: array
        Array of count values of bias image.

    Returns
    -------
    nobias: array
        Array of count values of twilight flat minus the bias
    '''




def sciimgfunc(data, avgdark, avgbias, normflat):
    '''
    A function that takes in a data array, an average dark array, an average bias array, and a normalized flat array for a CMOS sensor and 
    outputs a reduced science image.

    Parameters
    -----------
    data: array
        An array of the original data from the star image.
    avgdark: array
        An array of the counts from taking an exposure of dark sky.
    avgbias: array
        An array of the counts from taking an exposure of the bias (when the cover is on the CMOS)
    normflat: array
        An array of the counts from taking an exposure of a evenly lit patch of sky.

    Returns
    -------
    sci_correct: array
        A corrected array of the counts received in an image of a star.
    '''
    sci_correct = np.zeros([3522, 4656])
    for i in range(3522):
        for j in range(4656):
            newpix = (data[i,j]-avgdark[i,j]- avgbias)/(normflat[i,j])
            sci_correct[i,j] += newpix
    return sci_correct

def ccdgain(flat1, flat2, bias):
    nobias1 = np.zeros([3522, 4656])
    nobias2 = np.zeros([3522, 4656])
    for i in range(3522):
        for j in range(4656):
            nobias1[i,j] += (flat1[i,j]-bias[i,j])
            nobias2[i,j] += (flat2[i,j]-bias[i,j])
    
    A = nobias1[200:300,200:300]
    B = nobias2[200:300,200:300]
    fa = np.mean(A)
    fb = np.mean(B)
    r = fa/fb
    #B *r and Diff image calc.#
    Bxr = np.zeros([100,100])
    D = np.zeros([100,100])
    for i in range(100):
        for j in range(100):
            bee = B[i,j]*r
            Bxr[i,j] += bee
            bug = A[i,j] - Bxr[i,j]
            D[i,j] += bug
    print(fa)
    print(fb)
    print(r)
    plt.imshow(D)
    plt.colorbar()
    varD = np.var(D)
    varA = varD/(np.sqrt(2))

    print('Your F_a for the first flat is:',fa)
    print('Your F_b for the second flat is:', fb)
    print('Your σD is:', varD)
    print('Your σA is:', varA)
    return fa,fb, varD, varA

def l_sq_fit(x, y): # Calculates A, B, sigma A, sigma B, and sigma y for a given x and y array #
    ## calculates values for A and B for the equation y = A + Bx ##
    x_sqr = []
    xy = []
    xval = []
    yval = []
    for i in range(len(x)):   
        x_sqr.append((x[i])**2)
        xval.append(x[i])
    for j in range(len(y)):
        xy.append(x[j]*y[j])
        yval.append(y[j])
    sumx = np.sum(xval)
    sumxsqr = np.sum(x_sqr)
    sumy = np.sum(yval)
    sumxy = np.sum(xy)
    delta = (len(x)*sumxsqr)-(sumx**2)
    global Asqr
    Asqr = ((((sumxsqr)*(sumy))-(sumx)*(sumxy)))/delta
    global Bsqr
    Bsqr = float(((len(x)*sumxy)-(sumx*sumy))/delta)
    print("Your values for A and B are:", Asqr, Bsqr) 
    
    ## calculates unc. of y ##
    den = len(y) -2
    eqn_sum = 0
    for k in range(len(y)):
        new_eqn_sum = (y[k] - Asqr - (Bsqr*x[k]))**2
        eqn_sum += new_eqn_sum
    global sigma_y
    sigma_y = float(np.sqrt((1/den)* eqn_sum))
    print("Your uncertainty in y is:", sigma_y )
    
    ## calculates unc. of A and B ##
    x_squared = np.sum(x_sqr)
    global sigma_A
    sigma_A = float(sigma_y * np.sqrt((sumxsqr)/delta))
    global sigma_B
    sigma_B = float(sigma_y * np.sqrt((len(x))/delta))
    print("Your uncertainties for A and B are:", sigma_A, "and",  sigma_B )
    return Asqr, Bsqr, sigma_y, sigma_A, sigma_B

def inst_mag(image, dark, g, Nsky, Nr, t):
    cor_image = np.zeros[(3522,4656)]
    for i in range(3522):
        for j in range(4656):
            blob = image[i,j]-dark[i,j]
            cor_image[i,j] += blob
    Nnet = np.sum(cor_image)
    n = cor_image.size
    Nsky = np.median(dark)
    m = -2.5*np.log10(Nnet/t)
    snr = Nnet/(np.sqrt((Nnet*g)+(n*g*Nsky)+(n*Nr**2)))
    return m, snr
    

#########################################################################################################################################################  
    
# From Dr. Good's python library #
def implot(image,figsize=(15,13),cmap='gray_r',scale=0.5,colorbar=False,header=None,wcs=None,**kwargs):
    '''
    Plot an astronomical image, setting default options and easy tweaking of parameters
    This function is directly from the Yale Astro 330 course book by Imad Pasha and Marla Geha (2021 and following).    
    Parameters
    ----------
    image: array_like
        2D array containing an astronomical image to be plotted. Cutouts should be input as cutout.data.
    figsize: tuple, optional
        figure size to use. Default: (15,13)
    cmap: str, optional
        Colormap to use for the image. Default: 'gray_r'
    scale: float, optional
        By default, function will scale image to some number of standard deviations about the mean pixel value. Scale sets this number (or fraction). 
        Default: 0.5.
    colorbar: bool, optional
        Whether to add a colorbar or not. Default: False
    header: dict, optional
        If input, function will attempt to create a WCS object from header and plot in celestial coordinates. Default: None
    wcs: WCS object
        If input, the function will plot using a projection set by the WCS. Default: None
    **kwargs
        Additional arguments are passed to matplotlib plotting commands. Currently supported: vmin, vmax.
        
    Returns
    -------
    fig, ax
        figure and axes objects containing currently plotted data.
    '''
    fig, ax = plt.subplots(figsize=figsize)
    mu = np.mean(image)
    s = np.std(image)
    dvmin = mu - scale*s
    dvmax = mu + scale*s
    if all(['vmin','vmax']) in kwargs.keys():
        im = ax.imshow(image,origin='lower',cmap=cmap,vmin=kwargs['vmin'],vmax=kwargs['vmax'])
    elif 'vmin' in kwargs.keys():
        im = ax.imshow(image,origin='lower',cmap=cmap,vmin=kwargs['vmin'],vmax=dvmax)
    elif 'vmax' in kwargs.keys():
        im = ax.imshow(image,origin='lower',cmap=cmap,vmin=dvmin,vmax=kwargs['vmax'])
    else:
        im = ax.imshow(image,origin='lower',cmap=cmap,vmin=dvmin,vmax=dvmax)
    if colorbar:
        cbar = plt.colorbar(im,ax=ax)
    return fig, ax

def psf(center, width_x, width_y, window, inner_rad=300):
    '''
    Evaluates a donut-shaped PSF -- created by combining a 2D ring with a 2D gaussian
    
    Input
    ---
    center: tuple 
        position centroid
    width_x: int
        integer number of pixels to define total width of 2D Gaussian in x-dir
    width_y: int
        integer number of pixels to define total width of 2D Gaussian in y-dir
    window: int
        window size
    inner_rad: int, optional
        value for number of pixels in inner radius. Default: 300
    
    Ouput
    ----
    xx: array
        positions in x around center with size 2x window
    yy: array
        positions in y around center with size 2x window
    normalized: array
        normalized Ring2D * Gauss2D point spread function
    '''

    loc=np.array(center)
    xx, yy = np.meshgrid(np.arange(loc[0]-window,loc[0]+window),
                     np.arange(loc[1]-window,loc[1]+window))
    gauss = Gaussian2D.evaluate(xx,yy,amplitude=1,theta=0,x_mean=loc[0], y_mean=loc[1], x_stddev=width_x, y_stddev=width_y)
    ring = Ring2D.evaluate(xx,yy,1,loc[0],loc[1],inner_rad,width=2*window)
    combined = ring * gauss
    normalized = combined / (np.sum(combined))
    return xx, yy, normalized            

# Enter your file name from the command line as a string.
filename = 'jaden_data/vega_1-0001.fit'
# Alt: set your filename as a string
#filename='/path/to/file/star.fits'

# Default value is set to 1/2 of each dimension.
center=[2328, 1761]

# Load fits data and header
foo = fits.open(filename)
my_data = foo[0].data
my_header = foo[0].header
foo.close()


print("Click anywhere on the image to place a star and print coordinates.")
print("Press any key to close plot")

def on_click(event):
    print('Your current coords are ')
    print(f' coords {event.xdata} {event.ydata}')
    ax.plot(event.xdata,event.ydata,'*',ms='5')

def on_press(event):
        plt.close()

# Plot fits data and a pink circle, showing where the center point of graph is.
fig, ax = implot(my_data,figsize=[10,7])
plt.connect('button_press_event', on_click)
plt.connect('key_press_event', on_press)
ax.plot(center[0],center[1],'o', color='None', mec='m',ms=10,alpha=0.8)
plt.show()