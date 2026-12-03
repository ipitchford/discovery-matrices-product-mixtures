"""Render the sharp coefficient boundary for orders one through three."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

height = 3 ** 0.5 / 2
a = np.linspace(0, 1, 501)
# w1:w3 = (1-a):a, and 4 w2² = 3 w1 w3.
middle = np.sqrt(3 * a * (1-a)) / 2
w2 = middle / (1+middle)
x = (a + middle / 2)/(1+middle)
y = w2 * height
fig, ax = plt.subplots(figsize=(6.7,3.15))
ax.add_patch(Polygon([[0,0],[.5,height],[1,0]],closed=True,facecolor="#d7e6d7",edgecolor="none"))
ax.fill_between(x,0,y,color="#ead9db")
ax.plot(x,y,color="#633d53",linewidth=1.8)
ax.plot([0,.5,1,0],[0,height,0,0],color="#554c51",lw=.8)
ax.plot([2/7,.5],[0,height],ls=(0,(2,2)),lw=1,color="#6e6269")
eta=np.sqrt(30)/(14+np.sqrt(30))
ax.plot((1-eta)*2/7+eta*.5,eta*height,"o",ms=4.5,color="#633d53")
ax.plot(2/7,0,"o",ms=5.2,color="#70384c",clip_on=False)
ax.annotate("5 : 0 : 2",xy=(2/7,0),xytext=(2/7,-.09),ha="center",fontsize=9)
ax.plot(.5,height/3,"o",ms=4,color="#364e3b")
ax.annotate("Equal weights",xy=(.5,height/3),xytext=(.63,.36),fontsize=8.5,ha="left",arrowprops={"arrowstyle":"-","color":"#536155","lw":.7})
ax.text(.50,.56,"Exact search",ha="center",fontsize=11,color="#304c39",weight="medium")
ax.text(.57,.10,"Can fail",ha="center",fontsize=10.5,color="#693f52",weight="medium")
ax.text(-.019,-.011,"$U_1$",ha="right",va="top",fontsize=11)
ax.text(1.019,-.011,"$U_3$",ha="left",va="top",fontsize=11)
ax.text(.5,height+.035,"$U_2$",ha="center",fontsize=11)
ax.set(xlim=(-.12,1.12),ylim=(-.13,1.00),aspect="equal")
ax.set_axis_off()
fig.subplots_adjust(0,0,1,1)
fig.savefig(Path(__file__).with_name("weight-boundary.pdf"),bbox_inches="tight",pad_inches=.015)
