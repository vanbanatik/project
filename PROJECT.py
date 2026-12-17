import numpy as np
import matplotlib.pyplot as plt

def read_parameters(filename="parameters primer.txt"):
# В start_data позже заносится пара ключ-значение каждого вводного(длина глубина и т.д)
  start_data = {}

  try:
    with open(filename, "r", encoding="utf-8") as file:
      line_num = 0
      for line in file:
        line_num += 1
        clean_line = line.split("#")[0].strip()
        #Благодаря клинлайн можно будет пользователю комментарий оставить в txt файле
        if not clean_line:
            continue

        if "=" not in clean_line:
          raise ValueError(
              f"Ошибка в строке {line_num}: ожидается формат 'ключ = значение'."
          )
        key, value = clean_line.split("=", 1)
        start_data[key.strip().lower()] = value.strip()

  except FileNotFoundError as e:
    raise FileNotFoundError(
        f"Файл '{filename}' не найден. Создайте файл в папке перед запуском.") from e

  # Проверяем наличие всех обязательных ключей
  list_of_keys = ["profile_length", "num_layers", "depths", "velocities"]
  for key in list_of_keys:
    if key not in start_data:
      raise KeyError(f"Внутри файла '{filename}' отсутствует обязательный параметр: '{key}'.")

  # Преобразуем значения
  try:
    profile_length = float(start_data["profile_length"])
    num_layers = int(start_data["num_layers"])
    depths = []
    for x in start_data["depths"].split(","):
      if x.strip():
        depths.append(float(x.strip()))
    velocities = []
    for x in start_data["velocities"].split(","):
      clean_x = x.strip()
      if clean_x:
        velocities.append(float(clean_x))

  except ValueError as e:
    raise ValueError(
        f"Ошибка преобразования чисел в файле '{filename}': {e}"
    ) from e

  # Проверка ограничений задачи
  if profile_length <= 0:
    raise ValueError("Длина профиля (profile_length) должна быть больше 0.")

  if not (1 <= num_layers <= 3):
    raise ValueError("Количество слоёв (num_layers) должно быть от 1 до 3.")

  if len(depths) != num_layers:
    raise ValueError(
        f"Количество глубин ({len(depths)}) должно совпадатьс количеством"
        f" слоёв ({num_layers})."
    )

  if any(d <= 0 for d in depths):
    raise ValueError("глубины границ должны быть >0")

  if depths != sorted(depths) or len(set(depths)) != len(depths):
    raise ValueError(
        "Глубины границ должны возрастать"
    )

  if len(velocities) != num_layers + 1:
    raise ValueError(
        f"Количество скоростей ({len(velocities)}) должно быть равно"
        f" num_layers + 1 ({num_layers + 1})."
    )

  if any(v <= 0 for v in velocities):
    raise ValueError("скорости должны быть положительными.")

  # Проверка условия существования головных волн
  for i in range(len(velocities) - 1):
    if velocities[i] >= velocities[i + 1]:
      print(f"Предупреждение: скорость V {i+1} ({velocities[i]}) >= V {i+2}"
          f" ({velocities[i+1]}). Головная волна на этой границе не образуется.")

  return {
      "profile_length": profile_length,
      "num_layers": num_layers,
      "depths": depths,
      "velocities": velocities,}

def calculate_head_wave_points(params):
#Рассчитывает координаты X точек головления для каждой границы
  num_layers = params["num_layers"]
  depths = np.array(params["depths"], dtype=float)
  velocities = np.array(params["velocities"], dtype=float)

  # Вычисляем мощности слоёв из глубин залегания границ
  # np.diff вычисляет разности глубина минус предыдущая
  moshnost = np.diff(depths, prepend=0.0)
  head_points = []

  # m — номер границы (от 1 до num_layers)
  for m in range(1, num_layers + 1):
    v_podstilka = velocities[m]  # Скорость в подстилающем m-м слое
    v_upper = velocities[:m]  # Массив скоростей во всех вышележащих слоях
    h_upper = moshnost[:m]  # Массив мощностей всех вышележащих слоёв

    sin_alpha = v_upper / v_podstilka #по закону Снеллиуса (v_upper скорость в текущем слое, v_podtstilka скорость под границей)
    if np.any(sin_alpha >= 1.0):
      head_points.append(None)
    else:
      tan_alpha = sin_alpha/ np.sqrt(1.0-sin_alpha**2)
      x_nm = 2.0 * np.sum(h_upper * tan_alpha)
      head_points.append(float(x_nm))
  return head_points
  
def calculate_hodographs(params, head_points, num_points=500):
  profile_length = params["profile_length"]
  num_layers = params["num_layers"]
  depths = np.array(params["depths"], dtype=float)
  velocities = np.array(params["velocities"], dtype=float)
  moshnost = np.diff(depths, prepend=0.0)
  # Массив x-ов от 0 до L:
  x = np.linspace(0.0, profile_length, num_points)
  # Годограф прямой волны:
  h_s_w = x / velocities[0]
  # Годографы головных волн:
  head_hodographs = []

  for m in range(1, num_layers + 1):
    x_nm = head_points[m - 1]
# Условия если точки не существует 
# Или она за пределами profile_length
    if x_nm is None or x_nm > profile_length:
      head_hodographs.append(None)
      continue
# По порядку: 1-ое - скорость волны под m-ым слоем
# 2-ое - скорости во всех слоях над m-ым слоем
# 3-е - мощности всех слоев над m-ым
    v_podstilka = velocities[m]
    v_upper = velocities[:m]
    h_upper = moshnost[:m]

    sin_alpha = v_upper / v_podstilka
    cos_alpha = np.sqrt(1.0 - sin_alpha**2)
    t_0m = 2.0 * np.sum((h_upper * cos_alpha) / v_upper)

    # Считаю время только при x >= x_nm, до точки головления ставлю np.nan
    t_head = np.where(x >= x_nm, t_0m + x / v_podstilka, np.nan)
    head_hodographs.append(t_head)

  return {"x": x, "direct": h_s_w, "head_waves": head_hodographs}

params = read_parameters("parameters primer.txt")
x_golovleniya = calculate_head_wave_points(params)
hodographs = calculate_hodographs(params, x_golovleniya)
print (f'Прямая волна в начале профиля: t(0) = {hodographs['direct'][0]}, с')
print(f'Время прихода прямой волны в конце профиля: t(L) = {hodographs['direct'][-1]}, с')
m = 1
for x_val in x_golovleniya:
  if x_val is not None:
    print(f"  Граница {m}: X_N{m} = {x_val} м")
  else:
    print(f"  Граница {m}: головная волна не образуется")
  m += 1

#----БЛОК---- ПОСТРОЕНИЯ ---ГРАФИКОВ-----
x = hodographs["x"]
plt.figure()
plt.plot(x, hodographs["direct"], label="Прямая волна")

for i in range(len(hodographs["head_waves"])):
  t_head = hodographs["head_waves"][i]
  if t_head is not None:
    plt.plot(x, t_head, label=f"Головная волна {i + 1}")

plt.title("Годографы волн")
plt.xlabel("X, м")
plt.ylabel("t, с")
plt.grid(True)
plt.legend()

#Графики первых вступлений(минимумы прямой волны и всех головных)
t_first = hodographs["direct"].copy()
for t_head in hodographs["head_waves"]:
  if t_head is not None:
    t_first = np.fmin(t_first, t_head)

plt.figure()
plt.plot(x, t_first, color="red", label="Первые вступления")
plt.title("Годограф первых вступлений")
plt.xlabel("X, м")
plt.ylabel("t, с")
plt.grid(True)
plt.legend()



# === ГРАФИК 3 Лучевая схема
L = params["profile_length"]
H = params["depths"]
V = params["velocities"]
h = np.diff(H, prepend=0.0)

plt.figure(figsize=(10, 5))

# Поверхность и границы слоёв
plt.plot([0, L], [0, 0], color="black", linewidth=2, label="Поверхность")
for d in H:
  plt.plot([0, L], [d, d], color="gray", linestyle="--", linewidth=1.2)

colors = ["royalblue", "teal", "crimson"]

for m in range(1, len(H) + 1):
  x_nm = x_golovleniya[m - 1]
  if x_nm is None:
    continue

  c = colors[m - 1]
  x = [0.0]
  z = [0.0]
# Координаты изломов луча при спуске вниз
  for i in range(m):
    sin_a = V[i] / V[m] #по закону Снеллиуса (V[i] скорость в текущем слое, V[m] скорость под границей)
    tan_a = sin_a / np.sqrt(1.0 - sin_a**2)
    x.append(x[-1] + h[i] * tan_a)
    z.append(H[i])
#Разворачивает списки точек спуска задом наперёд (от границы к поверхности
  x_back = x[::-1]
  z_back = z[::-1]

  # Луч в точку головления
  x1 = x + [x_nm - xi for xi in x_back[1:]]
  z1 = z + z_back[1:]
  plt.plot(
      x1, z1, "-.", color=c, marker=".", markersize=5, label=f"Точка головления {m}"
  )

  # Луч в конец профиля L
  if x_nm <= L:
    x2 = x + [L - xi for xi in x_back]
    z2 = z + z_back
    plt.plot(
        x2, z2, "-", color=c, marker="^", markersize=5, label=f"Конец профиля (граница {m})"
    )

plt.gca().invert_yaxis()
plt.title("Схема распространения головных волн")
plt.xlabel("Координата профиля X, м")
plt.ylabel("Глубина Z, м")
plt.grid(True, linestyle=":", alpha=0.7)

# Выносим легенду вправо за пределы поля графика
plt.legend(bbox_to_anchor=(1.02, 1), loc="upper left")
plt.tight_layout()
plt.show()
