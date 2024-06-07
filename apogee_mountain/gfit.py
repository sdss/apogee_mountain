import copy
import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt
import pdb

def gfit_marginal(data,xinit,yinit,rad,verbose=False,plot=False) :
    """ do Gaussian fits to marginal distributions

        data (array-like) : input 2D array
        xinit, yinit (float) : initial positions
        rad (float) : radius for marginalizing and fitting
        verbose (bool) : show iterative centers
        plot (bool) : show plot

        Returns : xcoeff, ycoeff, each 4D arrays with (peak, cent, sig, back)
    """
    xold=0
    yold=0
    iter=0
    x = copy.copy(xinit)
    y = copy.copy(yinit)
    while iter<10 :
        x0=int(x)
        y0=int(y)
        xcoeff = gfit1d(data[y0-rad:y0+rad+1,:].sum(axis=0),x0,sig=rad/2.,rad=rad,back=0)
        ycoeff = gfit1d(data[:,x0-rad:x0+rad+1].sum(axis=1),y0,sig=rad/2.,rad=rad,back=0)
        if round(x) == xold and round(y) == yold : break
        xold = round(x)
        yold = round(y)
        if verbose: print(iter,x,y)
    if plot:
        plt.figure()
        xx = np.arange(x0-2*rad,x0+2*rad+1)
        plt.plot(xx,data[y0-rad:y0+rad+1,x0-2*rad:x0+2*rad+1].sum(axis=0))
        plt.plot(xx,gauss(xx,*xcoeff))
        plt.draw()
        plt.show()

    return xcoeff,ycoeff


def gfit1d(data,x0,rad=10,sig=3,back=None,verbose=False,plot=False) :
    """ Fit 1D gaussian
    """
    xx = np.arange(x0-rad,x0+rad+1)
    yy = data[x0-rad:x0+rad+1]
    peak=yy.argmax()+x0-rad
    xx = np.arange(peak-rad,peak+rad+1)
    yy = data[peak-rad:peak+rad+1]
    if back == None :
        p0 = [data[peak],peak,sig]
        bounds = ((yy.min(),peak-rad,0.3),(yy.max(),peak+rad,rad))
    else :
        p0 = [data[peak],peak,sig,yy.min()]
        bounds = ((yy.min(),peak-rad,0.3,yy.min()),(yy.max()+1.e-3,peak+rad,rad,yy.max()))

    coeff, var_matrix = curve_fit(gauss, xx, yy, p0=p0,bounds=bounds)
    if verbose: print(coeff)
    if plot :
        fit = gauss(xx,*coeff)
        plt.figure()
        plt.plot(xx,yy)
        plt.plot(xx,fit)
        plt.draw()
        plt.show()
    return coeff

def gauss(x, *p):
    """ Gaussian function
    """
    if len(p) == 3 :
        A, mu, sigma = p
        back = 0.
    elif len(p) == 4 :
        A, mu, sigma, back = p
    elif len(p) == 7 :
        A, mu, sigma, B, Bmu, Bsigma, back = p
        return A*np.exp(-(x-mu)**2/(2.*sigma**2))+B*np.exp(-(x-Bmu)**2/2.*Bsigma**2)+back

    return A*np.exp(-(x-mu)**2/(2.*sigma**2))+back

