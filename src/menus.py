"""Numbered terminal menus."""

from __future__ import annotations

LINE = "=" * 60


def print_menu(title: str, items: list) -> None:
    print("\n" + LINE)
    print(title)
    print(LINE)
    for number, item in enumerate(items, start=1):
        print(f"  {number}. {item}")
    print(LINE)


def ask_number(prompt: str, n_options: int) -> int:
    """Ask until a number from 1 to n_options is entered."""
    while True:
        answer = input(f"\n{prompt} (1-{n_options}): ").strip()
        if answer.isdigit() and 1 <= int(answer) <= n_options:
            return int(answer)
        print(f"Please enter a number between 1 and {n_options}.")
