@echo off
REM Double-click (Windows) to build all four example analyses and open them.
REM Needs Python installed (python.org; tick "Add Python to PATH").
cd /d "%~dp0"
python run.py configs/example_pairwise.json || goto :err
python run.py configs/example_proportion.json || goto :err
python run.py configs/example_nma.json || goto :err
python run.py configs/example_doseresponse.json || goto :err
echo.
echo Opening the four example reports...
start "" "output\example_pairwise.html"
start "" "output\example_proportion.html"
start "" "output\example_nma.html"
start "" "output\example_doseresponse.html"
echo.
echo To make your own: copy a file in configs\, edit the data, then run:
echo   python run.py configs\your_file.json
pause
exit /b 0
:err
echo.
echo Could not run. Is Python installed? https://www.python.org/downloads/
pause
exit /b 1
