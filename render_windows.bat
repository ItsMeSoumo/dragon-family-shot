@echo off
rem Double-click, or:  render_windows.bat [samples] [percent]     e.g. a quick test:  render_windows.bat 32 50
cd /d "%~dp0"
set S=%1
if "%S%"=="" set S=256
set P=%2
if "%P%"=="" set P=100
if not defined BLENDER for /d %%D in ("%ProgramFiles%\Blender Foundation\Blender 5.2*") do set "BLENDER=%%D\blender.exe"
if not defined BLENDER set BLENDER=blender
"%BLENDER%" --version || (echo Blender 5.2 not found. Install it, or run: set BLENDER=C:\path\to\blender.exe & pause & exit /b 1)
if not exist scene.blend "%BLENDER%" -b --factory-startup --python-exit-code 1 -P src\shot.py -- build || (echo BUILD FAILED & pause & exit /b 1)
"%BLENDER%" -b scene.blend --python-exit-code 1 -P src\render.py -- --out frames_%P% --samples %S% --percent %P% || (echo RENDER STOPPED - run again to continue & pause & exit /b 1)
where ffmpeg >nul 2>nul || (echo Frames are ready in frames_%P%. Install ffmpeg to make the mp4. & pause & exit /b 0)
"%BLENDER%" -b --factory-startup --python-exit-code 1 -P src\make_video.py -- frames_%P% dragon_shot_%P%.mp4
pause
