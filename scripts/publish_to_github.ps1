<#
.SYNOPSIS
    Runs the verification test suite, initializes Git, and pushes aging-spring-rg-csd to GitHub.
.DESCRIPTION
    Run from inside the unpacked aging-spring-rg-csd folder after creating an empty
    repository named 'aging-spring-rg-csd' on https://github.com/new.
#>

param(
    [string]$GitHubUser = "MarkVader9",
    [string]$RepoName   = "aging-spring-rg-csd",
    [switch]$SkipTests
)

$ErrorActionPreference = "Stop"

if (-not $SkipTests) {
    Write-Host "[1/4] Running verification test suite (unittest)..." -ForegroundColor Cyan
    python -m unittest discover -s tests -v
}

if (-not (Test-Path ".git")) {
    Write-Host "[2/4] Initializing Git repository on branch 'main'..." -ForegroundColor Cyan
    git init -b main
}

Write-Host "[3/4] Staging and committing repository files..." -ForegroundColor Cyan
git add .
git commit -m "Initial release: Goldenfeld RG, Bessel crossover, and stochastic CSD contrast for generalized aging spring"

$RemoteUrl = "https://github.com/$GitHubUser/$RepoName.git"
$ExistingRemote = git remote 2>$null
if ($ExistingRemote -contains "origin") {
    git remote set-url origin $RemoteUrl
} else {
    git remote add origin $RemoteUrl
}

Write-Host "[4/4] Pushing to $RemoteUrl ..." -ForegroundColor Cyan
git push -u origin main

Write-Host "`nDone! Repository published at: https://github.com/$GitHubUser/$RepoName" -ForegroundColor Green
