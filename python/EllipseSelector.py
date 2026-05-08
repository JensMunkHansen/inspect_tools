from matplotlib.widgets import  RectangleSelector
from matplotlib.widgets import  EllipseSelector

from matplotlib.patches import Ellipse

# Check method resolution order MyClassName.mro()
class EllipseSelector(RectangleSelector):
    """
    EllipseSelector behaves exactly like RectangleSelector, except the patch
    displayed is an ellipse.
    """
    def __init__(self, *args, **kwargs):
        if len(args) == 1 and args[0] == 'test':
            return EllipseSelectorTest()
#        RectangleSelector.__init__(self,*args, **kwargs)
        super(RectangleSelector,self).__init__(*args, **kwargs)

        self.to_draw = Ellipse((0,0), 0, 1,visible=False)
        self.to_draw.set_fill('none')
        self.to_draw.set_facecolor('none')
        self.ax.add_patch(self.to_draw)
        self.drawtype = 'ellipse'
        self.to_draw.set_clip_box(self.ax.bbox)

    def release(self, event):
        'on button release event'
        if self.eventpress is None or self.ignore(event): return
        # make the box/line invisible again
        self.to_draw.set_visible(False)
        self.canvas.draw()
        # release coordinates, button, ...
        self.eventrelease = event

        if self.spancoords=='data':
            xmin, ymin = self.eventpress.xdata, self.eventpress.ydata
            xmax, ymax = self.eventrelease.xdata, self.eventrelease.ydata
            # calculate dimensions of box or line get values in the right
            # order
        elif self.spancoords=='pixels':
            xmin, ymin = self.eventpress.x, self.eventpress.y
            xmax, ymax = self.eventrelease.x, self.eventrelease.y
        else:
            raise ValueError('spancoords must be "data" or "pixels"')

        if self.drawtype == 'ellipse':
            hwidth  = abs(xmax-xmin)
            hheight = abs(ymax-ymin)
            xmin = xmin - hwidth
            xmax = xmin + hwidth
            ymin = ymin - hheight
            ymax = ymin + hheight
        else:
            if xmin>xmax: xmin, xmax = xmax, xmin
            if ymin>ymax: ymin, ymax = ymax, ymin

        spanx = xmax - xmin
        spany = ymax - ymin
        xproblems = self.minspanx is not None and spanx<self.minspanx
        yproblems = self.minspany is not None and spany<self.minspany

        if (self.drawtype=='box') or (self.drawtype=='line'):
            """Box or line too small"""
            #self.eventpress = None
            #self.eventrelease = None
            return
        if (self.drawtype=='ellipse') and (xproblems and yproblems):
            """Ellipse too small"""
            #self.eventpress = None
            #self.eventrelease = None
            return
        self.onselect(self.eventpress, self.eventrelease)
                                              # call desired function
        self.eventpress = None                # reset the variables to their
        self.eventrelease = None              #   inital values
        return False

    def onmove(self, event):
        'on motion notify event if box/line/ellipse is wanted'
        if self.eventpress is None or self.ignore(event): return
        x,y = event.xdata, event.ydata            # actual position (with
                                                  #   (button still pressed)
        if self.drawtype == 'box':
            minx, maxx = self.eventpress.xdata, x # click-x and actual mouse-x
            miny, maxy = self.eventpress.ydata, y # click-y and actual mouse-y
            if minx>maxx: minx, maxx = maxx, minx # get them in the right order
            if miny>maxy: miny, maxy = maxy, miny
            self.update()
            return False
        if self.drawtype == 'line':
            self.to_draw.set_data([self.eventpress.xdata, x],
                                  [self.eventpress.ydata, y])
            self.update()
            return False
        if self.drawtype == 'ellipse':
            minx, maxx = self.eventpress.xdata, x # click-x and actual mouse-x
            miny, maxy = self.eventpress.ydata, y # click-y and actual mouse-y
            self.to_draw.width  = 2*(maxx-minx)     # set width and height of box
            self.to_draw.height = 2*(maxy-miny)
            self.to_draw.center = [minx, miny]
            self.update()

def EllipseSelectorTest():
    import numpy as np
    from matplotlib import pyplot as plt
    plt.ion()


    def onselect(eclick, erelease):
      'eclick and erelease are matplotlib events at press and release'
      print(' startposition : (%f, %f)' % (eclick.xdata, eclick.ydata))
      print(' endposition   : (%f, %f)' % (erelease.xdata, erelease.ydata))
      print(' used button   : %s' % (eclick.button))
      # TODO: Draw ellipse

    def toggle_selector(event):
        print(' Key pressed.')
        if event.key in ['Q', 'q'] and toggle_selector.RS.active:
            print(' RectangleSelector deactivated.')
            toggle_selector.RS.set_active(False)
        if event.key in ['A', 'a'] and not toggle_selector.RS.active:
            print(' RectangleSelector activated.')
            toggle_selector.RS.set_active(True)

    x = np.arange(100)/(99.0)
    y = np.sin(x)
    fig = plt.figure()
    ax = plt.subplot(111)
    ax.plot(x,y)

    toggle_selector.RS = EllipseSelector(ax, onselect, drawtype='box')
    plt.connect('key_press_event', toggle_selector)
    plt.show()
