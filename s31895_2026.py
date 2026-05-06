"""
Numer albumu: s31895
Data: 2026-05-06
Opis: Program generujący losowe sekwencje DNA w formacie FASTA wraz z analizą statystyk,
      wyszukiwaniem motywów, transkrypcją oraz translacją.
"""

import random


def generate_sequence(length: int) -> str:
    """Zwraca losową sekwencję DNA o zadanej długości."""
    seq = ''
    for c in range(length):
        seq += random.choice('ACGT')

    return seq


def calculate_stats(sequence: str) -> dict:
    """
    Zwraca słownik ze statystykami sekwencji.
    Klucze: 'A', 'C', 'G', 'T' (wartości float, %),
            'GC' (wartość float, %).
    Uwaga: małe litery (imię) są pomijane w obliczeniach.
    """
    counts = {'A': 0, 'C': 0, 'G': 0, 'T': 0}
    for nuc in sequence:
        counts[nuc] += 1

    n = len(sequence)

    stats = {nuc: round(counts[nuc] / n * 100, 2) for nuc in 'ACGT'}
    stats['GC'] = round((counts['G'] + counts['C']) / n * 100, 2)
    return stats


def insert_name(sequence: str, name: str) -> str:
    """
    Wstawia imię w losową pozycję sekwencji.
    Imię zapisane małymi literami, aby było wizualnie odróżnialne.
    """
    if not name:
        return sequence
    pos = random.randint(0, len(sequence))
    return sequence[:pos] + name.lower() + sequence[pos:]


def format_fasta(seq_id: str, description: str,
                 seq: str, line_width: int = 80) -> str:
    """
    Zwraca sformatowany rekord FASTA jako string.
    Nagłówek zaczyna się od '>', sekwencja łamana co line_width znaków.
    """
    # Linia nagłówkowa: >ID opis (opis opcjonalny)
    if description:
        header = f">{seq_id} {description}"
    else:
        header = f">{seq_id}"

    # Łamanie sekwencji na linie o szerokości dokładnie line_width znaków
    lines = [header]
    for i in range(0, len(seq), line_width):
        lines.append(seq[i:i + line_width])

    return '\n'.join(lines)


def validate_positive_int(prompt: str,
                          min_val: int = 1,
                          max_val: int = 100_000) -> int:
    """
    Pobiera od użytkownika liczbę całkowitą z zakresu [min_val, max_val].
    W przypadku błędu pyta ponownie zamiast kończyć wyjątkiem.
    """
    while True:
        raw = input(prompt)
        try:
            val = int(raw)
            if min_val <= val <= max_val:
                return val
            else:
                print(f"Błąd: wartość musi być liczbą całkowitą "
                      f"z zakresu [{min_val}, {max_val}].")
        except ValueError:
            print(f"Błąd: wartość musi być liczbą całkowitą "
                  f"z zakresu [{min_val}, {max_val}].")


def motyw(prompt: str, sequence: str) -> []:
    """
        Wyszukuje pozycje wszystkich wystąpień podanego motywu w sekwencji.
        Zwraca listę pozycji indeksowanych od 1.
        """
    motywLength = len(prompt)
    pos = []

    for i in range(len(sequence) - motywLength + 1):
        if sequence[i: i + motywLength] == prompt:
            pos.append(i + 1)
    return pos


def komplemntarne(sequence: str):
    """
        Generuje i zwraca parę: nić komplementarną oraz nić odwrotnie komplementarną
        dla podanej sekwencji wejściowej.
        """

    kompl = ''
    for i in range(0, len(sequence)):
        if sequence[i] == 'A':
            kompl += 'T'
        if sequence[i] == 'C':
            kompl += 'G'
        if sequence[i] == 'G':
            kompl += 'C'
        if sequence[i] == 'T':
            kompl += 'A'

    odwrotna = ''.join(reversed(kompl))
    return kompl, odwrotna


def transkrypcja(sequence: str) -> str:
    """
        Przeprowadza proces transkrypcji DNA na mRNA poprzez zamianę
        wszystkich wystąpień tyminy (T) na uracyl (U).
        """

    return sequence.replace('T', 'U')


def translacja(sequence: str) -> str:
    """
    Dokonuje translacji DNA na białko z użyciem standardowej tablicy kodonów.
    """

    #dictionary wszystkich mozliwych kodonów ACTG
    codon_table = {
        'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M', 'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
        'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K', 'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
        'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L', 'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
        'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q', 'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
        'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V', 'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
        'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E', 'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
        'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S', 'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
        'TAC': 'Y', 'TAT': 'Y', 'TAA': '_', 'TAG': '_', 'TGC': 'C', 'TGT': 'C', 'TGA': '_', 'TGG': 'W',
    }

    protein = ""

    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i + 3]

        protein += codon_table.get(codon, '?')

    return protein


def main():
    # Pobranie i walidacja długości sekwencji
    length = validate_positive_int("Podaj długość sekwencji: ")

    # Pobranie i walidacja ID (bez białych znaków)
    while True:
        seq_id = input("Podaj ID sekwencji: ").strip()
        if not seq_id:
            print("Błąd: ID nie może być puste.")
        else:
            break

    # Opis jest opcjonalny
    description = input("Podaj opis sekwencji: ").strip()

    # Imię do wstawienia w sekwencję
    name = input("Podaj imię: ").strip()

    # Generowanie czystej sekwencji biologicznej
    sequence = generate_sequence(length)

    # Obliczenie statystyk PRZED wstawieniem imienia
    stats = calculate_stats(sequence)

    # Wstawienie imienia w losową pozycję
    sequence_with_name = insert_name(sequence, name)

    # podpunkt 3
    mot = input("podaj motyw: ").strip()
    pozycje_motywu = motyw(mot, sequence)

    # podpunkt 4
    komp, odwrotna = komplemntarne(sequence)

    # podpunkt 5
    tra = transkrypcja(sequence)

    # podpunkt 6
    bialko = translacja(sequence)

    # Formatowanie i zapis do pliku FASTA
    fasta_content = format_fasta(seq_id, description, sequence_with_name)
    fasta_komplemntarne = format_fasta(seq_id=f"{seq_id}_komplemntarne", description='', seq=komp)
    fasta_odwrotne = format_fasta(seq_id=f"{seq_id}_odwrotne", description='', seq=odwrotna)
    fasta_transkrypcja = format_fasta(seq_id=f"{seq_id}_transkrypcja", description='', seq=tra)
    fasta_bialko = format_fasta(seq_id=f"{seq_id}_bialko", description='', seq=bialko)

    filename = f"{seq_id}.fasta"

    #zapis do pliku
    with open(filename, 'w') as f:
        f.write(fasta_content + "\n")
        f.write(fasta_komplemntarne + "\n")
        f.write(fasta_odwrotne + "\n")
        f.write(fasta_transkrypcja + "\n")
        f.write(fasta_bialko + "\n")
        f.write('\n')

    print(f"\nSekwencja zapisana do pliku: {filename}")

    # Wypisanie statystyk
    print(f"\nStatystyki sekwencji (n={length}):")
    for nuc in 'ACGT':
        print(f"  {nuc}: {stats[nuc]:.2f}%")
    print(f"  GC-content: {stats['GC']:.2f}%")

    print(f"\nPozycje Motywu: {pozycje_motywu}")


if __name__ == "__main__":
    main()
