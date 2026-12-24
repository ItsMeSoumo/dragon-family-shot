GIANT DRAGON AND FAMILY OVER THE WATERFALL
A 10 second cinematic shot (240 frames, 24 fps, 2048 x 858), built 100% by code in Blender.
Original dragon designs: a giant father, a mother and three little ones.

WHAT YOU NEED
  Blender 5.2 (built and tested with 5.2.6)   https://www.blender.org/download/
  ffmpeg, only to join the frames into an mp4  https://ffmpeg.org/download.html
  16 GB RAM. A graphics card is strongly recommended.

RENDER IT
  Windows:    double-click render_windows.bat
  Linux/Mac:  ./render_linux_mac.sh
  Quick test: render_windows.bat 32 50        (32 samples, half size)
              ./render_linux_mac.sh 32 50
  Result: dragon_shot_100.mp4, and the frames as 16-bit PNG in frames_100.
  You can stop at any time. Start it again and it continues with the missing frames.
  If you change samples or the scene, delete the old frames folder first.

STEP BY STEP (any computer or render farm)
  1. Build the scene:   blender -b --factory-startup -P src/shot.py -- build --pack
     This writes scene.blend with all textures inside, so that one file can go to any farm.
  2. Render frames:     blender -b scene.blend -P src/render.py -- --out frames --start 1 --end 240
     Options: --samples 256  --percent 100  --step 1  --no-blur  --device AUTO|CPU|OPTIX|CUDA|HIP|METAL|ONEAPI
     Use other --start and --end values to split the work over many computers.
     4K width: --percent 188
  3. Make the video:    python src/make_video.py frames dragon_shot.mp4
     Adds soft glow, a film curve, a light vignette and fine grain.

LOOK AT IT FIRST
  blender -b --factory-startup -P src/shot.py -- build --preview     makes a lighter scene_preview.blend
  Good frames to check: 30, 100, 150, 170, 222

GITHUB ACTIONS (optional)
  Put this whole folder in a public repository, open Actions > Render dragon shot > Run workflow.
  It has no graphics card, so it splits the shot into 40 parts. If a part runs out of time,
  choose "Re-run failed jobs": finished frames are kept. The mp4 is at the bottom of the run page.

TIME
  Measured on a laptop with built-in Intel Arc graphics:
    building the scene            about 1.5 minutes
    half size, 32 samples         about 80 seconds a frame   = about 5.5 hours for the whole shot
    full size, 64 samples         3 to 4.5 minutes a frame   = about 13 to 18 hours
    full size, 256 samples        not measured; expect up to about 17 minutes a frame = up to 3 days
  A strong graphics card will be much faster. 64 samples already looks clean, because the noise is removed after rendering.
  Rendering used about 10 GB of memory.
  Only single test frames and a fast grey motion check were made. The complete video has not been rendered yet,
  so make the half-size version first and watch it before the final render.

FILES
  src/shot.py        the shot: flight paths, camera, timing, render settings
  src/dragon.py      dragon sculpt, skeleton, wings
  src/anim.py        flight: wing beat, glide, roar, look, blink, banking
  src/mats.py        scales, wing skin, horns, eyes, colours of each dragon
  src/env.py         mountains, gorge, waterfalls, lake, forest, mist, sky, sun
  test_frames/       five test pictures
  src/render.py      renders and continues      src/make_video.py  joins and grades
  assets/            textures and sky

EASY CHANGES (src/shot.py)
  Length: SECONDS.  Dragon size: scale= in FAM.  Flight: the path lists (time, x, y, z in metres).
  Delete scene.blend after a change, so that it is built again.

CREDITS
  Textures and sky from Poly Haven (polyhaven.com), CC0, free for commercial use:
  rock_face_03, cliff_side, aerial_rocks_02, leafy_grass, evening_road_01_puresky.
