@echo off
rem Starts the bigfish-pypeline app on Windows: double-click this file in File Explorer.
setlocal

rem The conda environment that holds bigfish-pypeline.
set "ENV_NAME=bigfish-msp"
if defined BIGFISH_PYPELINE_ENV set "ENV_NAME=%BIGFISH_PYPELINE_ENV%"

echo Starting bigfish-pypeline. The app will open in your web browser in a moment.
echo Keep this window open while you use the app. Closing it, or pressing Ctrl+C here, stops the app.
echo A batch that has already started keeps running after the app stops; to stop a batch, use Cancel on the Batch page.
echo.

rem Usual installation folders, Miniforge first; then the conda named by CONDA_EXE or found on the PATH.
set "CONDA_ROOT="
call :try_folder "%USERPROFILE%\miniforge3"
if not defined CONDA_ROOT call :try_folder "%USERPROFILE%\mambaforge"
if not defined CONDA_ROOT call :try_folder "%USERPROFILE%\miniconda3"
if not defined CONDA_ROOT call :try_folder "%USERPROFILE%\anaconda3"
if not defined CONDA_ROOT call :try_folder "%LOCALAPPDATA%\miniforge3"
if not defined CONDA_ROOT call :try_folder "%ProgramData%\miniforge3"
if not defined CONDA_ROOT if defined CONDA_EXE call :try_program "%CONDA_EXE%"
if not defined CONDA_ROOT call :try_path
if not defined CONDA_ROOT goto no_conda

call "%CONDA_ROOT%\condabin\conda.bat" activate "%ENV_NAME%"
if errorlevel 1 goto no_env
if not defined CONDA_PREFIX goto no_command
if not exist "%CONDA_PREFIX%\Scripts\bigfish-pypeline.exe" goto no_command

"%CONDA_PREFIX%\Scripts\bigfish-pypeline.exe" app %*
set "APP_EXIT=%ERRORLEVEL%"
if not "%APP_EXIT%"=="0" goto app_problem
endlocal
exit /b 0

:no_conda
echo.
echo Problem: conda was not found on this computer, so the app cannot start.
echo bigfish-pypeline needs Miniforge, which provides conda. Download it from https://conda-forge.org/download/
echo then set up bigfish-pypeline as described under Installation in README.md, in the bigfish-pypeline folder.
goto stop_with_problem

:no_env
echo.
echo Problem: the conda environment %ENV_NAME% was not found, so the app cannot start.
echo Create it as described under Installation in README.md, in the bigfish-pypeline folder.
goto stop_with_problem

:no_command
echo.
echo Problem: the conda environment %ENV_NAME% does not hold the bigfish-pypeline command, so the app cannot start.
echo Set up the environment again as described under Installation in README.md, in the bigfish-pypeline folder.
goto stop_with_problem

:app_problem
echo.
echo The app stopped because of a problem; the message above says what went wrong.
echo.
pause
endlocal & exit /b %APP_EXIT%

rem Waits for a key so that the message can be read, then stops.
:stop_with_problem
echo.
pause
endlocal
exit /b 1

rem Takes a conda installation folder if it holds conda's set-up for this window.
:try_folder
if exist "%~f1\condabin\conda.bat" set "CONDA_ROOT=%~f1"
exit /b 0

rem Takes the installation folder of a given conda program (in Scripts or condabin).
:try_program
call :try_folder "%~dp1.."
exit /b 0

rem Takes the installation folder of the first conda found on the PATH.
:try_path
for /f "delims=" %%P in ('where conda 2^>nul') do (
    if not defined CONDA_ROOT call :try_program "%%P"
)
exit /b 0
