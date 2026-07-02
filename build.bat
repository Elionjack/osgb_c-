@echo off
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvarsall.bat" x64
cd /d E:\learning\osg_cjiajia
cmake --build out\build\x64-Debug
