# Frames -> graded mp4 (needs ffmpeg).   python src/make_video.py frames dragon_shot.mp4
import subprocess, sys, os, glob
# also works inside Blender:  blender -b -P src/make_video.py -- frames dragon_shot.mp4
a=sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else sys.argv[1:]; d=a[0] if a else 'frames'; o=a[1] if len(a)>1 else 'dragon_shot.mp4'; fr=sorted(glob.glob(os.path.join(d,'frame_*.png')))
if not fr: sys.exit('No frames in '+d)
n=[int(os.path.basename(f)[6:10]) for f in fr]; gaps=sorted(set(range(n[0],n[-1]+1))-set(n))
if gaps: sys.exit(f'Missing frames: {gaps}. Render them first.')
# soft bloom, gentle film curve, light vignette and grain
g=("[0:v]format=gbrp12le,split[a][b];[b]colorlevels=rimin=0.62:gimin=0.62:bimin=0.62,gblur=sigma=22[bl];[a][bl]blend=all_mode=screen:all_opacity=0.34,"
   "curves=all='0/0.008 0.25/0.24 0.5/0.51 0.75/0.785 1/0.992',colorbalance=rs=-0.015:bs=0.025:rh=0.01,colorchannelmixer=rr=1.055:rg=-0.050:rb=-0.005:gr=-0.015:gg=1.020:gb=-0.005:br=-0.015:bg=-0.050:bb=1.065,vignette=PI/9,noise=alls=3:allf=t,crop=trunc(iw/2)*2:trunc(ih/2)*2,scale=out_color_matrix=bt709:out_range=tv,format=yuv420p[v]")
subprocess.run(['ffmpeg','-y','-framerate','24','-start_number',str(n[0]),'-i',os.path.join(d,'frame_%04d.png'),'-filter_complex',g,'-map','[v]','-c:v','libx264','-crf','14','-preset','slow','-colorspace','bt709','-color_primaries','bt709','-color_trc','bt709','-movflags','+faststart',o],check=True); print('Saved',o)
