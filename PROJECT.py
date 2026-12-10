import numpy as np

def read_parameters(filename="parameters primer.txt"):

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
    depths = [float(x.strip()) for x in start_data["depths"].split(",") if x.strip()]
    velocities = [float(x.strip()) for x in start_data["velocities"].split(",") if x.strip()]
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
    raise ValueError("глубины границ должны быть положительными.")

  if depths != sorted(depths) or len(set(depths)) != len(depths):
    raise ValueError(
        "Глубины границ должны возрастать (например: 100, 350)."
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
      "velocities": velocities,
  }


# Пример использования для дальнейших пунктов задачи
if __name__ == "__main__":
  try:
    params = read_parameters("parameters primer.txt")

    L = params["profile_length"]
    N = params["num_layers"]
    H = params["depths"]
    V = params["velocities"]

    print("Параметры успешно загружены:")
    print(f" Длина профиля: {L} м")
    print(f"  Количество слоёв: {N}")
    print(f"  Глубины границ: {H} м")
    print(f"  Скорости в слоях: {V} м/c")

  except Exception as error:
    print(f"Ошибка при чтении параметров: {error}")

#дальше пока неготовый код
def calculate_head_wave_points(params):
  """Рассчитывает координаты X точек головления для каждой границы."""
  num_layers = params["num_layers"]
  depths = np.array(params["depths"], dtype=float)
  velocities = np.array(params["velocities"], dtype=float)

  # Вычисляем мощности (толщины) слоёв h_i из глубин залегания границ
  # np.diff вычисляет разности: [depths[0] - 0, depths[1] - depths[0], ...]
  moshnost = np.diff(depths, prepend=0.0)
  head_points = []

  # m — номер границы (от 1 до num_layers)
  for m in range(1, num_layers + 1):
    v_podstilka = velocities[m]  # Скорость в подстилающем m-м слое
    v_upper = velocities[:m]  # Массив скоростей во всех вышележащих слоях
    h_upper = moshnost[:m]  # Массив мощностей всех вышележащих слоёв

    sin_alpha = v_upper / v_podstilka
    if np.any(sin_alpha >= 1.0):
      head_points.append(None)
    else:
      tan_alpha = sin_alpha/ np.sqrt(1.0-sin_alpha)
      x_nm = 2.0 * np.sum(h_upper * tan_alpha)
      head_points.append(float(x_nm))
  return head_points
  
def calculate_hodographs(params, head_points, num_points=500):
  profile_length = params["profile_length"]
  num_layers = params["num_layers"]
  depths = np.array(params["depths"], dtype=float)
  velocities = np.array(params["velocities"], dtype=float)
  moshnost = np.diff(depths, prepend=0.0)
  if len(head_points) < num_layers:
    raise ValueError(
        f"Ожидалось {num_layers} точек головления, но получено"
        f" {len(head_points)}: {head_points}")

  # Массив x-ов от 0 до L:
  x=np.linspace(0.0,profile_length,num_points)
  # Годограф прямой волны:
  h_s_w = x / velocities[0]
  # Годографы головных волн:
  head_hodographs = []
  for m in range(1, num_layers+1):
    x_nm = head_points[m-1]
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
  sin_alpha = v_upper/v_podstilka
  cos_alpha = np.sqrt(1.0 - sin_alpha**2)
  # Время на нулевом удалении
  t_0m = 2.0 *np.sum((h_upper * cos_alpha) /v_upper)
  return {"x": x, "direct": h_s_w, "head_waves":head_hodographs}

params = read_parameters("parameters primer.txt")
x_golovleniya = calculate_head_wave_points(params)
hodographs = calculate_hodographs(params, x_golovleniya)
print (f'Прямая волна в начале профиля: t(0) = {hodographs['direct'][0]}, с')
print(f'Время прихода прямой волны в конце профиля: t(L) = {hodographs['direct'][-1]}, с')
m = 1
for x_val in x_golovleniya:
  if x_val is not None:
    print(f"  Граница {m}: X_N{m} = {x_val:.2f} м")
  else:
    print(f"  Граница {m}: головная волна не образуется")
  m += 1