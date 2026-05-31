# -*- coding: utf-8 -*-
"""
================================================================
  Реализация электронной цифровой подписи по ГОСТ Р 34.10-2012
  Поддержка вариантов: 256 бит и 512 бит
  Хэш-функция: ГОСТ Р 34.11-2012 (Стрибог) через библиотеку pygost
================================================================
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass
from typing import Optional, Tuple

from pygost.gost34112012256 import GOST34112012256
from pygost.gost34112012512 import GOST34112012512


# ----------------------------------------------------------------
#  Параметры эллиптических кривых (приложение А ГОСТ Р 34.10-2012)
# ----------------------------------------------------------------

@dataclass(frozen=True)
class CurveParams:
    """Набор параметров эллиптической кривой по ГОСТ Р 34.10-2012."""
    name: str
    bit_length: int
    p: int   # модуль конечного поля
    a: int   # коэффициент a
    b: int   # коэффициент b
    q: int   # порядок циклической подгруппы
    px: int  # x базовой точки P
    py: int  # y базовой точки P


# Приложение А.1 — 256-битный вариант
GOST_256 = CurveParams(
    name="ГОСТ Р 34.10-2012 (256 бит)",
    bit_length=256,
    p=0x8000000000000000000000000000000000000000000000000000000000000431,
    a=0x7,
    b=0x5FBFF498AA938CE739B8E022FBAFEF40563F6E6A3472FC2A514C0CE9DAE23B7E,
    q=0x8000000000000000000000000000000150FE8A1892976154C59CFC193ACCF5B3,
    px=0x2,
    py=0x08E2A8A0E65147D4BD6316030E16D19C85C97F0A9CA267122B96ABBCEA7E8FC8,
)

# Приложение А.2 — 512-битный вариант
GOST_512 = CurveParams(
    name="ГОСТ Р 34.10-2012 (512 бит)",
    bit_length=512,
    p=0x4531ACD1FE0023C7550D267B6B2FEE80922B14B2FFB90F04D4EB7C09B5D2D15DF1D852741AF4704A0458047E80E4546D35B8336FAC224DD81664BBF528BE6373,
    a=0x7,
    b=0x1CFF0806A31116DA29D8CFA54E57EB748BC5F377E49400FDD788B649ECA1AC4361834013B2AD7322480A89CA58E0CF74BC9E540C2ADD6897FAD0A3084F302ADC,
    q=0x4531ACD1FE0023C7550D267B6B2FEE80922B14B2FFB90F04D4EB7C09B5D2D15DA82F2D7ECB1DBAC719905C5EECC423F1D86E25EDBE23C595D644AAF187E6E6DF,
    px=0x24D19CC64572EE30F396BF6EBBFD7A6C5213B3B3D7057CC825F91093A68CD762FD60611262CD838DC6B60AA7EEE804E28BC849977FAC33B4B530F1B120248A9A,
    py=0x2BB312A43BD2CE6E0D020613C857ACDDCFBF061E91E5F2C3F32447C259F39B2C83AB156D77F1496BF7EB3351E1EE4E43DC1A18B91B24640B6DBB92CB1ADD371E,
)


# ----------------------------------------------------------------
#  Утилиты модульной арифметики
# ----------------------------------------------------------------

class ModularMath:
    """Базовые операции модульной арифметики."""

    @staticmethod
    def extended_euclid(a: int, b: int) -> Tuple[int, int, int]:
        """Расширенный алгоритм Евклида: возвращает (gcd, x, y)."""
        old_r, r = a, b
        old_s, s = 1, 0
        old_t, t = 0, 1
        while r != 0:
            quotient = old_r // r
            old_r, r = r, old_r - quotient * r
            old_s, s = s, old_s - quotient * s
            old_t, t = t, old_t - quotient * t
        return old_r, old_s, old_t

    @classmethod
    def mod_inv(cls, value: int, modulus: int) -> int:
        """Обратный элемент по модулю."""
        gcd, x, _ = cls.extended_euclid(value % modulus, modulus)
        if gcd != 1:
            raise ValueError("Обратный элемент не существует")
        return x % modulus


# ----------------------------------------------------------------
#  Эллиптическая кривая и операции над точками
# ----------------------------------------------------------------

Point = Optional[Tuple[int, int]]  # None — точка в бесконечности


class EllipticCurve:
    """Эллиптическая кривая в форме y^2 = x^3 + a*x + b (mod p)."""

    def __init__(self, params: CurveParams):
        self.params = params
        self.base = (params.px, params.py)

    def add(self, p1: Point, p2: Point) -> Point:
        """Сложение двух точек на кривой."""
        if p1 is None:
            return p2
        if p2 is None:
            return p1

        x1, y1 = p1
        x2, y2 = p2
        p = self.params.p

        # Точки, обратные друг другу
        if x1 == x2 and (y1 + y2) % p == 0:
            return None

        if p1 == p2:
            # Удвоение точки: λ = (3x^2 + a) / (2y)
            num = (3 * x1 * x1 + self.params.a) % p
            den = ModularMath.mod_inv((2 * y1) % p, p)
        else:
            # Сложение разных точек: λ = (y2 - y1) / (x2 - x1)
            num = (y2 - y1) % p
            den = ModularMath.mod_inv((x2 - x1) % p, p)

        lam = (num * den) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def scalar_mult(self, k: int, point: Point) -> Point:
        """Скалярное умножение точки методом double-and-add."""
        if k % self.params.q == 0 or point is None:
            return None
        if k < 0:
            x, y = point
            return self.scalar_mult(-k, (x, (-y) % self.params.p))

        result: Point = None
        addend: Point = point
        while k > 0:
            if k & 1:
                result = self.add(result, addend)
            addend = self.add(addend, addend)
            k >>= 1
        return result


# ----------------------------------------------------------------
#  Хэширование Стрибог через pygost (256 / 512)
# ----------------------------------------------------------------

class StribogHasher:
    """Обёртка над pygost для двух режимов хэширования."""

    BUFFER_SIZE = 8192

    def __init__(self, bit_length: int):
        if bit_length == 256:
            self._algo = GOST34112012256
        elif bit_length == 512:
            self._algo = GOST34112012512
        else:
            raise ValueError("Поддерживаются только 256 и 512 бит")
        self.bit_length = bit_length

    def hash_bytes(self, data: bytes) -> int:
        """Хэш блока байтов → целое число."""
        digest = self._algo(data).digest()
        # pygost возвращает digest в little-endian — переворачиваем
        return int.from_bytes(digest[::-1], byteorder="big")

    def hash_file(self, path: str) -> int:
        """Хэш файла, читаемого блоками."""
        hasher = self._algo()
        with open(path, "rb") as fh:
            while chunk := fh.read(self.BUFFER_SIZE):
                hasher.update(chunk)
        digest = hasher.digest()
        return int.from_bytes(digest[::-1], byteorder="big")


# ----------------------------------------------------------------
#  Управление ключами
# ----------------------------------------------------------------

class KeyManager:
    """Генерация, сохранение и загрузка ключей."""

    def __init__(self, curve: EllipticCurve):
        self.curve = curve

    def generate(self) -> Tuple[int, Point]:
        """Сгенерировать пару (d, Q = d*P)."""
        q = self.curve.params.q
        byte_len = (q.bit_length() + 7) // 8
        while True:
            candidate = int.from_bytes(os.urandom(byte_len), "big")
            if 0 < candidate < q:
                break
        public = self.curve.scalar_mult(candidate, self.curve.base)
        return candidate, public

    def derive_public(self, private_key: int) -> Point:
        """Вычислить открытый ключ по закрытому."""
        return self.curve.scalar_mult(private_key, self.curve.base)

    @staticmethod
    def save_private(private_key: int, path: str) -> None:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(f"{private_key:x}\n")

    @staticmethod
    def load_private(path: str) -> int:
        with open(path, "r", encoding="utf-8") as fh:
            return int(fh.read().strip(), 16)

    @staticmethod
    def save_public(public_key: Point, path: str) -> None:
        if public_key is None:
            raise ValueError("Открытый ключ не может быть бесконечно удалённой точкой")
        x, y = public_key
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(f"{x:x}\n{y:x}\n")

    @staticmethod
    def load_public(path: str) -> Point:
        with open(path, "r", encoding="utf-8") as fh:
            x = int(fh.readline().strip(), 16)
            y = int(fh.readline().strip(), 16)
        return (x, y)


# ----------------------------------------------------------------
#  Формирование и проверка подписи
# ----------------------------------------------------------------

class GOSTSigner:
    """Формирование подписи по ГОСТ Р 34.10-2012."""

    def __init__(self, curve: EllipticCurve):
        self.curve = curve

    def sign(self, hash_value: int, private_key: int,
             k_override: Optional[int] = None,
             trace: bool = True) -> Tuple[int, int]:
        """Сформировать подпись (r, s) для целочисленного хэша."""
        q = self.curve.params.q

        # Шаг 1: приведение хэша
        e = hash_value % q
        if e == 0:
            e = 1
        if trace:
            print(f"  [шаг 1] e = {e:x}")

        while True:
            # Шаг 2: выбор одноразового числа k
            if k_override is not None:
                k = k_override % q
            else:
                byte_len = (q.bit_length() + 7) // 8
                k = int.from_bytes(os.urandom(byte_len), "big") % q
            if k == 0:
                continue
            if trace:
                print(f"  [шаг 2] k = {k:x}")

            # Шаг 3: C = k*P, r = x_C mod q
            c_point = self.curve.scalar_mult(k, self.curve.base)
            if c_point is None:
                continue
            r = c_point[0] % q
            if trace:
                print(f"  [шаг 3] C.x = {c_point[0]:x}")
                print(f"  [шаг 3] r   = {r:x}")
            if r == 0:
                if k_override is not None:
                    raise ValueError("При указанном k получено r = 0")
                continue

            # Шаг 4: s = (r*d + k*e) mod q
            s = (r * private_key + k * e) % q
            if trace:
                print(f"  [шаг 4] s = {s:x}")
            if s == 0:
                if k_override is not None:
                    raise ValueError("При указанном k получено s = 0")
                continue

            return r, s


class GOSTVerifier:
    """Проверка подписи по ГОСТ Р 34.10-2012."""

    def __init__(self, curve: EllipticCurve):
        self.curve = curve

    def verify(self, hash_value: int, signature: Tuple[int, int],
               public_key: Point, trace: bool = True) -> bool:
        """Проверить подпись (r, s) для целочисленного хэша."""
        r, s = signature
        q = self.curve.params.q

        # Шаг 1: 0 < r, s < q
        if not (0 < r < q and 0 < s < q):
            if trace:
                print("  [шаг 1] r или s вне допустимого диапазона")
            return False

        # Шаг 2: e = hash mod q
        e = hash_value % q
        if e == 0:
            e = 1
        if trace:
            print(f"  [шаг 2] e = {e:x}")

        # Шаг 3: v = e^(-1) mod q
        v = ModularMath.mod_inv(e, q)
        if trace:
            print(f"  [шаг 3] v = {v:x}")

        # Шаг 4: z1 = s*v mod q, z2 = -r*v mod q
        z1 = (s * v) % q
        z2 = (-r * v) % q
        if trace:
            print(f"  [шаг 4] z1 = {z1:x}")
            print(f"  [шаг 4] z2 = {z2:x}")

        # Шаг 5: C' = z1*P + z2*Q
        point1 = self.curve.scalar_mult(z1, self.curve.base)
        point2 = self.curve.scalar_mult(z2, public_key)
        c_prime = self.curve.add(point1, point2)
        if c_prime is None:
            return False
        big_r = c_prime[0] % q
        if trace:
            print(f"  [шаг 5] R = {big_r:x}")

        # Шаг 6: R == r ?
        return big_r == r


# ----------------------------------------------------------------
#  Работа с файлом подписи
# ----------------------------------------------------------------

class SignatureFile:
    """Сохранение и загрузка подписи."""

    @staticmethod
    def save(signature: Tuple[int, int], path: str) -> None:
        r, s = signature
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(f"{r:x}\n{s:x}\n")

    @staticmethod
    def load(path: str) -> Tuple[int, int]:
        with open(path, "r", encoding="utf-8") as fh:
            r = int(fh.readline().strip(), 16)
            s = int(fh.readline().strip(), 16)
        return r, s


# ----------------------------------------------------------------
#  Консольный интерфейс
# ----------------------------------------------------------------

class ConsoleApp:
    """Интерактивное меню работы с ЭЦП."""

    DEFAULT_MESSAGE_FILE = "message.txt"
    DEFAULT_PRIVATE_FILE = "private_key.pem"
    DEFAULT_PUBLIC_FILE = "public_key.pem"
    DEFAULT_SIGNATURE_FILE = "signature.bin"

    def __init__(self):
        self.params: Optional[CurveParams] = None
        self.curve: Optional[EllipticCurve] = None
        self.hasher: Optional[StribogHasher] = None
        self.key_mgr: Optional[KeyManager] = None
        self.signer: Optional[GOSTSigner] = None
        self.verifier: Optional[GOSTVerifier] = None

    # ---- настройка режима ----

    def select_mode(self) -> None:
        """Выбор длины ключа."""
        print("\n" + "=" * 60)
        print("  Выбор варианта ГОСТ Р 34.10-2012")
        print("=" * 60)
        print("  1) 256 бит (стандартный, приложение А.1)")
        print("  2) 512 бит (усиленный, приложение А.2)")
        while True:
            choice = input("Ваш выбор: ").strip()
            if choice == "1":
                self.params = GOST_256
                break
            if choice == "2":
                self.params = GOST_512
                break
            print("  Введите 1 или 2")

        self.curve = EllipticCurve(self.params)
        self.hasher = StribogHasher(self.params.bit_length)
        self.key_mgr = KeyManager(self.curve)
        self.signer = GOSTSigner(self.curve)
        self.verifier = GOSTVerifier(self.curve)
        print(f"\n  Активный режим: {self.params.name}\n")

    # ---- ввод хэша от пользователя ----

    def _obtain_hash(self, action: str) -> int:
        """Запросить хэш: из файла или ввести вручную."""
        print(f"\n  Источник данных для {action}:")
        print("  1) Файл (будет вычислен Стрибог)")
        print("  2) Ввести готовый хэш в шестнадцатеричном виде")
        while True:
            choice = input("  Выбор: ").strip()
            if choice == "1":
                path = input(f"  Путь к файлу [{self.DEFAULT_MESSAGE_FILE}]: ").strip()
                path = path or self.DEFAULT_MESSAGE_FILE
                if not os.path.isfile(path):
                    print(f"  Файл {path} не найден")
                    continue
                value = self.hasher.hash_file(path)
                print(f"  Хэш файла: {value:x}")
                return value
            if choice == "2":
                hex_str = input("  Хэш (hex): ").strip().replace(" ", "")
                try:
                    return int(hex_str, 16)
                except ValueError:
                    print("  Некорректный hex")
                    continue
            print("  Введите 1 или 2")

    # ---- пункты меню ----

    def action_generate_keys(self) -> None:
        print("\n--- Генерация ключевой пары ---")
        d, q_point = self.key_mgr.generate()
        print(f"  d   = {d:x}")
        print(f"  Q.x = {q_point[0]:x}")
        print(f"  Q.y = {q_point[1]:x}")

        save = input("\n  Сохранить в файлы? (y/n): ").strip().lower()
        if save == "y":
            self.key_mgr.save_private(d, self.DEFAULT_PRIVATE_FILE)
            self.key_mgr.save_public(q_point, self.DEFAULT_PUBLIC_FILE)
            print(f"  Закрытый ключ → {self.DEFAULT_PRIVATE_FILE}")
            print(f"  Открытый ключ → {self.DEFAULT_PUBLIC_FILE}")

    def action_enter_private(self) -> None:
        print("\n--- Ручной ввод закрытого ключа ---")
        hex_str = input("  d (hex): ").strip().replace(" ", "")
        try:
            d = int(hex_str, 16)
        except ValueError:
            print("  Некорректный hex")
            return
        if not (0 < d < self.params.q):
            print("  Значение вне диапазона (0, q)")
            return

        q_point = self.key_mgr.derive_public(d)
        print(f"  Q.x = {q_point[0]:x}")
        print(f"  Q.y = {q_point[1]:x}")

        save = input("\n  Сохранить ключи в файлы? (y/n): ").strip().lower()
        if save == "y":
            self.key_mgr.save_private(d, self.DEFAULT_PRIVATE_FILE)
            self.key_mgr.save_public(q_point, self.DEFAULT_PUBLIC_FILE)
            print(f"  Сохранено в {self.DEFAULT_PRIVATE_FILE} и {self.DEFAULT_PUBLIC_FILE}")

    def action_sign(self) -> None:
        print("\n--- Формирование подписи ---")

        hash_val = self._obtain_hash("подписи")

        priv_path = input(
            f"\n  Файл с закрытым ключом [{self.DEFAULT_PRIVATE_FILE}]: "
        ).strip() or self.DEFAULT_PRIVATE_FILE
        try:
            d = self.key_mgr.load_private(priv_path)
        except (FileNotFoundError, ValueError) as exc:
            print(f"  Ошибка чтения ключа: {exc}")
            return

        k_input = input("\n  Использовать собственный k? (введите hex или Enter): ").strip()
        k_override = None
        if k_input:
            try:
                k_override = int(k_input.replace(" ", ""), 16)
            except ValueError:
                print("  Некорректный hex, k будет случайным")

        print("\n  Промежуточные значения:")
        try:
            r, s = self.signer.sign(hash_val, d, k_override=k_override, trace=True)
        except ValueError as exc:
            print(f"  Ошибка подписи: {exc}")
            return

        print(f"\n  Подпись:")
        print(f"  r = {r:x}")
        print(f"  s = {s:x}")

        save = input(f"\n  Сохранить в {self.DEFAULT_SIGNATURE_FILE}? (y/n): ").strip().lower()
        if save == "y":
            SignatureFile.save((r, s), self.DEFAULT_SIGNATURE_FILE)
            print(f"  Подпись сохранена → {self.DEFAULT_SIGNATURE_FILE}")

    def action_verify(self) -> None:
        print("\n--- Проверка подписи ---")

        hash_val = self._obtain_hash("проверки")

        pub_path = input(
            f"\n  Файл с открытым ключом [{self.DEFAULT_PUBLIC_FILE}]: "
        ).strip() or self.DEFAULT_PUBLIC_FILE
        try:
            q_point = self.key_mgr.load_public(pub_path)
        except (FileNotFoundError, ValueError) as exc:
            print(f"  Ошибка чтения открытого ключа: {exc}")
            return

        print("\n  Источник подписи:")
        print("  1) Файл")
        print("  2) Ввести (r, s) вручную")
        while True:
            sig_choice = input("  Выбор: ").strip()
            if sig_choice == "1":
                sig_path = input(
                    f"  Путь к файлу подписи [{self.DEFAULT_SIGNATURE_FILE}]: "
                ).strip() or self.DEFAULT_SIGNATURE_FILE
                try:
                    r, s = SignatureFile.load(sig_path)
                except (FileNotFoundError, ValueError) as exc:
                    print(f"  Ошибка чтения подписи: {exc}")
                    return
                break
            if sig_choice == "2":
                try:
                    r = int(input("  r (hex): ").strip().replace(" ", ""), 16)
                    s = int(input("  s (hex): ").strip().replace(" ", ""), 16)
                except ValueError:
                    print("  Некорректный hex")
                    return
                break
            print("  Введите 1 или 2")

        print("\n  Промежуточные значения:")
        ok = self.verifier.verify(hash_val, (r, s), q_point, trace=True)
        print()
        if ok:
            print("  >>> Подпись ВЕРНА <<<")
        else:
            print("  >>> Подпись НЕВЕРНА <<<")

    # ---- главный цикл ----

    def run(self) -> None:
        self.select_mode()
        while True:
            print("\n" + "-" * 60)
            print(f"  Режим: {self.params.name}")
            print("-" * 60)
            print("  1) Сгенерировать ключевую пару")
            print("  2) Ввести закрытый ключ вручную")
            print("  3) Сформировать подпись")
            print("  4) Проверить подпись")
            print("  5) Сменить режим (256 ↔ 512)")
            print("  0) Выход")

            choice = input("\n  Действие: ").strip()
            if choice == "1":
                self.action_generate_keys()
            elif choice == "2":
                self.action_enter_private()
            elif choice == "3":
                self.action_sign()
            elif choice == "4":
                self.action_verify()
            elif choice == "5":
                self.select_mode()
            elif choice == "0":
                print("\n  Завершение работы.")
                return
            else:
                print("  Неизвестный пункт меню")


# ----------------------------------------------------------------
#  Точка входа
# ----------------------------------------------------------------

def main() -> int:
    try:
        ConsoleApp().run()
    except KeyboardInterrupt:
        print("\n\n  Прервано пользователем.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())