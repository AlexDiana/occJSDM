# Installing the occJSDM assistant (MCP) server

This page gets the optional occJSDM MCP server running under Posit Assistant, either on your own Mac or in a Posit Cloud project. You do not need it to use the package. For what the four tools do, how artifacts are written and what has been tested, see the [server usage guide](paper2agent/USAGE.md).

Cloning this repository does not install the server. The server needs a Python environment and its own R runtime, built from the occJSDM 0.4.1 source tarball, and Git carries neither. Everything is in one download, `occJSDM-cloud-pilot-v0.4.1.zip`, attached to the [v0.4.1-beta release](https://github.com/AlexDiana/occJSDM/releases/tag/v0.4.1-beta).

To update an earlier installation, such as the 0.3.2 one, install the new version in place of the old one rather than over it: the server refuses a runtime built from any other occJSDM version, and the restore needs a new runtime folder. Rename the old folder first, for example `mv ~/occJSDM-mcp ~/occJSDM-mcp-0.3.2` on a Mac or `mv mcp/paper2agent mcp/paper2agent-0.3.2` in the Cloud project, then follow the steps below. The new folder has the same paths as the old one, so the projects' settings entries keep working once Assistant is restarted. That holds only if the new folder ends up exactly where the old one was, so if you installed the old one somewhere else, such as `~/src/occJSDM-mcp`, rename it there and unpack the new one there too. You can then skip the steps that edit the settings file. Delete the renamed folder after the check at the end passes.

## On your own Mac

You install the server once, into its own folder outside any Git repository. Any number of projects, such as your occJSDM clone or a workshop folder, can then use that one installation. Each project only needs an entry in its own `.posit/assistant/settings.json` that points at it. Installing never touches your projects' tracked files.

These steps follow the restore recorded on macOS 27 (arm64) with R 4.6.1. The restore took about 7 minutes on an Apple silicon Mac with a fast connection, mostly installing 60 R packages, so allow 10 to 30 minutes. Keep using the same Terminal tab from step 2 onwards.

1.  Check the prerequisites. You need R 4.6.1, Python 3.11 or later, the Xcode command line tools, a Fortran compiler for R, and Homebrew's `gettext`.

    ``` sh
    Rscript --version
    python3 --version
    ls /opt/homebrew/opt/gettext/include
    ```

2.  Download the zip and unpack it. The unpacked folder is called `occJSDM-mcp`. The commands put it in your home folder, so replace `~` after `-d` with another folder, such as `~/src`, if you prefer. The folder must not exist already.

    ``` sh
    cd ~/Downloads
    curl -fL -O https://github.com/AlexDiana/occJSDM/releases/download/v0.4.1-beta/occJSDM-cloud-pilot-v0.4.1.zip
    unzip -q occJSDM-cloud-pilot-v0.4.1.zip -d ~
    cd ~/occJSDM-mcp
    ```

3.  Create the Python environment.

    ``` sh
    python3 -m venv occJSDM-env && ./occJSDM-env/bin/python -m pip install -r src/requirements.txt
    ```

4.  Restore the R runtime into a new folder. The two exports are the macOS workarounds. `MACOSX_DEPLOYMENT_TARGET` stops the Fortran compiler passing clang an invalid minimum macOS version, and the throwaway Makevars file lets the `rpart` build find Homebrew's gettext headers. That file replaces your own `~/.R/Makevars` for this Terminal session only. The restore checks the occJSDM source tarball against its pinned hash, so a damaged download is rejected. The target folder must not exist yet, so after a failed attempt delete `local-r-runtime` before retrying.

    ``` sh
    export MACOSX_DEPLOYMENT_TARGET=15.0
    export R_MAKEVARS_USER="$(mktemp)"
    echo 'CPPFLAGS += -I/opt/homebrew/opt/gettext/include' > "$R_MAKEVARS_USER"
    Rscript --vanilla r-runtime/restore-runtime.R "$PWD/local-r-runtime" 2>&1 | tee restore.log
    ```

    The last line should say that the restore and its isolated origin and version checks passed.

5.  Print the settings entry for a project. Set `PROJECT` to the folder you open in RStudio, then run the block from `~/occJSDM-mcp`. The server writes its results to an `artifacts` folder inside `PROJECT`, and it can only read data files under `PROJECT`.

    ``` sh
    PROJECT="$HOME/src/occJSDM"
    cat <<EOF
    {
      "mcpServers": {
        "occJSDM": {
          "type": "local",
          "command": ["$PWD/occJSDM-env/bin/python", "$PWD/src/occJSDM_mcp.py"],
          "environment": {
            "P2A_PROJECT_ROOT": "$PROJECT",
            "P2A_R_PROJECT": "$PWD/local-r-runtime",
            "P2A_RSCRIPT": "$(which Rscript)",
            "P2A_TIMEOUT_SECONDS": "600"
          },
          "timeout": 30000
        }
      }
    }
    EOF
    ```

6.  Put the printed entry into the project's settings file. Posit Assistant reads `.posit/assistant/settings.json` inside the project folder to find its MCP servers. Folders whose names start with a dot are hidden in Finder, so open the file from the R console in RStudio. Use the same folder as `PROJECT` in step 5.

    ``` r
    settings <- "~/src/occJSDM/.posit/assistant/settings.json"
    dir.create(dirname(settings), recursive = TRUE, showWarnings = FALSE)
    file.edit(settings)
    ```

    What to do next depends on what the file holds.

    -   **It is new or empty.** Paste everything that step 5 printed, from the first `{` to the last `}`, and save.

    -   **It already has an `occJSDM` entry**, from an earlier installation. Compare the paths with the ones step 5 printed. If they are the same, change nothing. If they differ, replace the old paths with the printed ones and save.

    -   **It has other settings but no `occJSDM` entry.** Keep those settings and add the new entry beside them. If the file has no `mcpServers` section, copy the printed `"mcpServers": { ... }` section in after the last existing setting, and put a comma between the two. For example, if the file was

        ``` json
        {
          "permission": { "existing": "settings" }
        }
        ```

        it becomes the following, where `...` stands for the lines step 5 printed.

        ``` json
        {
          "permission": { "existing": "settings" },
          "mcpServers": {
            "occJSDM": { ... }
          }
        }
        ```

        If the file already has an `mcpServers` section for another server, add only the `"occJSDM": { ... }` part inside that section, again with a comma between the two servers.

    Then check that the file is valid. This should print `TRUE`; if it does not, the usual cause is a missing or extra comma.

    ``` r
    jsonlite::validate(paste(readLines(settings, warn = FALSE), collapse = "\n"))
    ```

    **Do not commit this file.** It holds paths that exist only on your computer. The occJSDM and occJSDM-workshop repositories already tell Git to ignore it, along with the `artifacts` folder where the server saves its results. If your project is another Git repository, add the lines `.posit/assistant/` and `artifacts/` to its `.gitignore`.

    **Using the server in another project.** Each project has its own settings file, but they can all share this one installation. For each further project, set `PROJECT` to its folder and repeat steps 5 and 6. Do not repeat steps 1 to 4.

7.  Restart the Posit Assistant session, trust the workspace when asked, and enter your model provider's key in Assistant's own credential settings, never in the project. Then follow the check at the end of this page.

## On Posit Cloud

Posit Cloud is Linux, so nothing needs the Mac workarounds. The restore took about 13 minutes on Cloud.

1.  Upload `occJSDM-cloud-pilot-v0.4.1.zip` from the release page to the root of the Cloud project with the Files pane. Cloud unpacks it into a folder called `occJSDM-mcp`. Delete the zip afterwards.

2.  In the Terminal tab, move the folder into place, then create the Python environment and restore the R runtime.

    ``` sh
    cd /cloud/project && mkdir -p mcp && mv occJSDM-mcp mcp/paper2agent
    ```

    ``` sh
    cd /cloud/project/mcp/paper2agent && python3 -m venv occJSDM-env && ./occJSDM-env/bin/python -m pip install -r src/requirements.txt
    ```

    ``` sh
    cd /cloud/project/mcp/paper2agent && Rscript --vanilla r-runtime/restore-runtime.R "$PWD/cloud-r-runtime" 2>&1 | tee restore.log
    ```

3.  Register the server. If the project has no `.posit/assistant/settings.json` yet, copy the template. Otherwise keep the file and add the template's `occJSDM` entry to it, as step 6 for the Mac shows.

    ``` sh
    mkdir -p /cloud/project/.posit/assistant && cp /cloud/project/mcp/paper2agent/class/posit-assistant-settings.template.json /cloud/project/.posit/assistant/settings.json
    ```

4.  Trust the workspace in Posit Assistant, choose a model, and enter the provider's key in Assistant's credential settings. Then follow the check below.

## Checking that it connected

Send `/mcp` in Posit Assistant. The Session information panel should have an MCP Servers section listing occJSDM as Connected. The panel does not list tools, so ask the model which occJSDM tools it has. It should name exactly `validate_data`, `fit_model`, `diagnostics` and `summarise_fit`, shown as `mcp__occJSDM__validate_data` and so on.

If the panel has no MCP Servers section at all, Assistant did not load any server:

- The `occJSDM` entry is missing from the `.posit/assistant/settings.json` of the project you actually opened.
- The workspace is not trusted. Assistant silently omits project-defined servers from an untrusted workspace.
- The settings file is not valid JSON, for example a missing comma after merging.

If occJSDM is listed but not Connected, a path in the entry is wrong or the runtime is missing. Run the server by hand to see the error. A healthy server prints nothing and waits for input, so stop it with Control-C. On Cloud, use the `/cloud/project/mcp/paper2agent` folder and `cloud-r-runtime`.

``` sh
cd ~/occJSDM-mcp
P2A_R_PROJECT="$PWD/local-r-runtime" ./occJSDM-env/bin/python src/occJSDM_mcp.py
```
