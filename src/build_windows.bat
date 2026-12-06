@echo off
rem Build with MinGW-w64 g++ (for example from MSYS2). The extra flag avoids a crash
rem caused by 32-byte AVX stores on the 16-byte aligned Windows stack.
g++ -O3 -march=native -mprefer-vector-width=128 -std=c++17 -pthread qgen.cpp -o qgen.exe || goto :err
g++ -O3 -march=native -std=c++17 bf.cpp -o bf.exe || goto :err
qgen.exe selftest
pause
exit /b 0
:err
echo Build failed.
pause
